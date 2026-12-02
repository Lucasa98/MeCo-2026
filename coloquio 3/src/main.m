% =========================================================================
%  Coloquio 3 - Mecánica Computacional 2026
%  MEF 2D (Galerkin) con elementos isoparamétricos Q4 y T3:
%
%       -div(k grad phi) + c phi = Q     en Omega
%
%  Ejecutar desde la carpeta src/:      >> main
%  Reproduce todas las tablas (../informe/tablas/*.tex) y las figuras
%  (../informe/figs/*.pdf) del informe.
%
%  Archivos:
%    main.m              este script (parámetros + partes C1 a C4)
%    resolver_malla.m    malla + CC + MEF + post-proceso para un nivel n
%    generar_malla.m     malla Q4/T3 refinada n x n, conforme en el lado 2-3
%    armar_cc.m          tabla de condiciones por lado -> DIR, NEU, ROB
%    fem2d_heat*.m       MEF de la práctica (ensamble, CC y solución)
%    evaluar_punto.m     phi en un punto cualquiera (elemento + mapeo inverso)
%    integral_phi.m      int_Omega phi dOmega
%    balance_calor.m     reacciones en nodos Dirichlet y balance de calor
%    graficar_*.m        figuras;  exportar_figura.m  guarda en PDF
% =========================================================================
clear; close all; clc; more off;

%% ========================================================================
%  1. PARÁMETROS DEL PROBLEMA                       <<< MODIFICAR AQUÍ >>>
%  ========================================================================
prob.k = 1;          % conductividad
prob.c = 0.25;       % coeficiente de reacción
prob.Q = 2;          % fuente volumétrica

% Vértices del dominio (numeración de la consigna)
prob.V = [0 0;       % 1
          4 0;       % 2
          4 3;       % 3
          0 2;       % 4
          6 1];      % 5

% Condiciones de contorno por lado                 <<< MODIFICAR AQUÍ >>>
%   'DIR' -> @(x,y) valor prescripto
%   'NEU' -> q = -k dphi/dn   (flujo saliente prescripto)
%   'ROB' -> [h phi_inf]       (-k dphi/dn = h (phi - phi_inf))
% Lados disponibles: L12, L25, L53, L43, L14 (cualquier orden de filas).
prob.CC = {
    'L12', 'DIR', @(x,y) 20 - 2.5*x;
    'L25', 'DIR', @(x,y) 5*x - 10;
    'L14', 'NEU', 0;
    'L43', 'NEU', 2;
    'L53', 'ROB', [2 5];
};

% Puntos de control (se pueden agregar filas)       <<< MODIFICAR AQUÍ >>>
prob.puntos = [1.5   1.0;      % P_Q4
               14/3  4/3];     % P_T3
nombres = {'P_Q4', 'P_T3'};

% Niveles de refinamiento; el último es la referencia <<< MODIFICAR AQUÍ >>>
n_lista = [1 2 4 8 16 32 64];

% Salidas
guardar  = true;                          % exportar figuras/tablas al informe
dir_figs = fullfile('..','informe','figs');
dir_tabs = fullfile('..','informe','tablas');
if guardar
    if ~exist(dir_figs,'dir'), mkdir(dir_figs); end
    if ~exist(dir_tabs,'dir'), mkdir(dir_tabs); end
end

%% ========================================================================
%  2. PARTE C1: malla gruesa (n = 1) y comparación con el cálculo manual
%  ========================================================================
fprintf('=================== C1: malla gruesa (n = 1) ===================\n');
s1 = resolver_malla(prob,1);

% --- matrices y vectores elementales (comparar con B1 y B2) ---
for e = 1 : size(s1.icone,1)
    if s1.icone(e,4) == -1
        elem = s1.icone(e,1:3); nom = 'T3';
    else
        elem = s1.icone(e,:);   nom = 'Q4';
    end
    X  = s1.xnode(elem,:);
    Kd = fem2d_heat_genK(X,prob.k,prob.k);    % difusión
    Me = fem2d_heat_genC(X);                  % "masa": int N_i N_j
    Fe = fem2d_heat_genF(X,prob.Q);           % fuente
    fprintf('\n--- Elemento %d (%s), nodos %s ---\n', e, nom, mat2str(elem));
    fprintf('K difusión (fracciones):\n');   disp(rats(Kd));
    fprintf('int N_i N_j (fracciones):\n');  disp(rats(Me));
    fprintf('K^e = K difusión + c int N_i N_j:\n'); disp(Kd + prob.c*Me);
    fprintf('F^e fuente (fracciones):\n');    disp(rats(Fe'));
end

% --- contornos Neumann y Robin (comparar con B3) ---
fprintf('\nNEU [n1 n2 q]:\n');            disp(s1.NEU);
fprintf('ROB [n1 n2 h phi_inf]:\n');      disp(s1.ROB);

% --- sistema global antes de imponer Dirichlet (comparar con B4) ---
fprintf('Sistema global K (antes de Dirichlet):\n'); disp(full(s1.Ksis));
fprintf('Vector global F (antes de Dirichlet):\n');  disp(full(s1.Fsis'));
libres = setdiff(1:s1.model.nnodes, s1.DIR(:,1));
fprintf('Nodos Dirichlet: %s   Nodos libres: %s\n', mat2str(s1.DIR(:,1)'), mat2str(libres));
Kll = full(s1.Ksis(libres,libres));
Fll = full(s1.Fsis(libres) - s1.Ksis(libres,s1.DIR(:,1))*s1.DIR(:,2));
fprintf('Sistema reducido K_LL phi_L = F_L - K_LD phi_D:\n');
disp([Kll, Fll]);

% --- resultados y comparación con el cálculo manual (Parte B) ---
% Valores del cálculo manual (exactos, ver informe). Sólo válidos para los
% datos originales de la consigna.
manual.phi    = [20; 10; 2.48311003227; 10.2164497044; 20];
manual.puntos = [12.4885041378; 10.8277033441];
manual.I      = 136.276452762;

fprintf('\nValores nodales (n = 1):\n');
fprintf('  nodo        x        y        phi MEF        phi manual      |dif|\n');
for i = 1 : 5
    fprintf('  %3d   %7.3f  %7.3f   %13.8f  %13.8f   %8.1e\n', i, ...
        s1.xnode(i,1), s1.xnode(i,2), s1.PHI(i), manual.phi(i), abs(s1.PHI(i)-manual.phi(i)));
end
for k = 1 : size(prob.puntos,1)
    fprintf('  phi(%s) = %.8f   coord. naturales = (%.6f, %.6f)', nombres{k}, ...
        s1.phi_puntos(k), s1.nat_puntos(k,1), s1.nat_puntos(k,2));
    if k <= numel(manual.puntos)
        fprintf('   [manual: %.8f]', manual.puntos(k));
    end
    fprintf('\n');
end
fprintf('  int phi dOmega = %.8f   [manual: %.8f]\n', s1.integral, manual.I);
B1 = balance_calor(s1.xnode,s1.icone,s1.PHI,s1.Ksis,s1.Fsis,s1.DIR,s1.NEU,s1.ROB,s1.model);
fprintf('  Reacciones nodales (calor entrante) en nodos %s: %s\n', ...
    mat2str(s1.DIR(:,1)'), mat2str(B1.R',6));

if guardar
    fid = fopen(fullfile(dir_tabs,'malla1.tex'),'w');
    fprintf(fid,'%% Generado por src/main.m (C1)\n');
    fprintf(fid,'\\begin{tabular}{cccccc}\n\\toprule\n');
    fprintf(fid,'Nodo & $x$ & $y$ & Tipo & $\\phi$ manual (B4) & $\\phi$ programa (C1) \\\\\n\\midrule\n');
    for i = 1 : 5
        if any(s1.DIR(:,1) == i), tipo = 'Dirichlet'; else, tipo = 'libre'; end
        fprintf(fid,'%d & %g & %g & %s & %.6f & %.6f \\\\\n', i, s1.xnode(i,1), ...
            s1.xnode(i,2), tipo, manual.phi(i), s1.PHI(i));
    end
    fprintf(fid,'\\bottomrule\n\\end{tabular}\n');
    fclose(fid);
end

%% ========================================================================
%  3. PARTES C2 y C3: refinamiento y convergencia
%  ========================================================================
fprintf('\n=================== C2-C3: refinamiento ===================\n');
nm = numel(n_lista);
np = size(prob.puntos,1);
res.n = n_lista(:);
res.nnodes = zeros(nm,1); res.nelem = zeros(nm,1);
res.phiP = zeros(nm,np);  res.I = zeros(nm,1); res.t = zeros(nm,3);
S = cell(nm,1);                             % soluciones de cada malla

for m = 1 : nm
    s = resolver_malla(prob,n_lista(m));
    S{m} = s;
    res.nnodes(m) = s.model.nnodes;
    res.nelem(m)  = s.model.nelem;
    res.phiP(m,:) = s.phi_puntos';
    res.I(m)      = s.integral;
    res.t(m,:)    = s.tiempos;
    fprintf('n = %3d | nodos = %6d | elem = %6d |', n_lista(m), res.nnodes(m), res.nelem(m));
    for k = 1 : np
        fprintf(' phi(%s) = %.8f |', nombres{k}, res.phiP(m,k));
    end
    fprintf(' int = %.8f | t = %.2f s (malla %.2f, MEF %.2f, post %.2f)\n', ...
        res.I(m), sum(res.t(m,:)), res.t(m,1), res.t(m,2), res.t(m,3));
end
sref = s;                                   % solución de la malla más fina

% Errores respecto de la malla más fina y orden observado
%   e_n = |v_n - v_ref|,   p = log(e_n / e_2n) / log(2)
V   = [res.phiP, res.I];                    % columnas: puntos..., integral
E   = abs(V(1:end-1,:) - V(end,:));
nE  = n_lista(1:end-1)';
P   = log(E(1:end-1,:)./E(2:end,:)) ./ log(nE(2:end)./nE(1:end-1));
% Orden "de Richardson" (sin usar la referencia):
%   p = log(|v_n - v_n/2| / |v_2n - v_n|) / log(2)
D   = abs(diff(V));
PR  = log(D(1:end-1,:)./D(2:end,:)) ./ log(2);

fprintf('\nErrores respecto de n = %d y orden observado:\n', n_lista(end));
for m = 1 : nm-1
    fprintf('n = %3d |', nE(m));
    fprintf(' e = %10.3e', E(m,:));
    if m > 1, fprintf(' | p = '); fprintf('%6.3f ', P(m-1,:)); end
    fprintf('\n');
end
fprintf('Orden de Richardson (columnas: puntos..., integral):\n');
disp([n_lista(2:end-1)', PR]);

fprintf('\nMalla más fina (n = %d):\n', n_lista(end));
Bf = balance_calor(sref.xnode,sref.icone,sref.PHI,sref.Ksis,sref.Fsis, ...
                   sref.DIR,sref.NEU,sref.ROB,sref.model);

if guardar
    % --- Tabla de valores ---
    fid = fopen(fullfile(dir_tabs,'conv_valores.tex'),'w');
    fprintf(fid,'%% Generado por src/main.m (C3)\n');
    fprintf(fid,'\\begin{tabular}{rrrccc}\n\\toprule\n');
    fprintf(fid,'$n$ & Nodos & Elem. & $\\phi(P_{Q4})$ & $\\phi(P_{T3})$ & $\\int_\\Omega\\phi\\,d\\Omega$ \\\\\n\\midrule\n');
    for m = 1 : nm
        fprintf(fid,'%d & %d & %d & %.6f & %.6f & %.5f \\\\\n', n_lista(m), ...
            res.nnodes(m), res.nelem(m), res.phiP(m,1), res.phiP(m,2), res.I(m));
    end
    fprintf(fid,'\\bottomrule\n\\end{tabular}\n');
    fclose(fid);

    % --- Tabla de errores y órdenes ---
    fid = fopen(fullfile(dir_tabs,'conv_errores.tex'),'w');
    fprintf(fid,'%% Generado por src/main.m (C3). Referencia: n = %d\n', n_lista(end));
    fprintf(fid,'\\begin{tabular}{rcccccc}\n\\toprule\n');
    fprintf(fid,' & \\multicolumn{2}{c}{$\\phi(P_{Q4})$} & \\multicolumn{2}{c}{$\\phi(P_{T3})$} & \\multicolumn{2}{c}{$\\int_\\Omega\\phi\\,d\\Omega$} \\\\\n');
    fprintf(fid,'\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\n');
    fprintf(fid,'$n$ & $e_n$ & $p$ & $e_n$ & $p$ & $e_n$ & $p$ \\\\\n\\midrule\n');
    for m = 1 : nm-1
        fprintf(fid,'%d', nE(m));
        for j = 1 : 3
            fprintf(fid,' & %s', num_tex(E(m,j)));
            if m > 1, fprintf(fid,' & %.2f', P(m-1,j)); else, fprintf(fid,' & --'); end
        end
        fprintf(fid,' \\\\\n');
    end
    fprintf(fid,'\\bottomrule\n\\end{tabular}\n');
    fclose(fid);
end

% --- Gráfico log-log del error ---
f = figure('visible','off');
h = 1 ./ nE;                                % tamaño relativo de malla
loglog(h, E(:,1), 'o-', 'LineWidth',1.2); hold on;
loglog(h, E(:,2), 's-', 'LineWidth',1.2);
loglog(h, E(:,3), 'd-', 'LineWidth',1.2);
hr = [h(end) 0.5];                          % pendientes de referencia
y0 = min(E(end,:))/2;
loglog(hr, y0*(hr/hr(1)),    'k--');
loglog(hr, y0*(hr/hr(1)).^2, 'k:');
hold off; grid on;
xlabel('h / h_1 = 1/n'); ylabel(sprintf('|v_n - v_{%d}|', n_lista(end)));
legend('\phi(P_{Q4})','\phi(P_{T3})','\int \phi d\Omega','O(h)','O(h^2)', ...
       'Location','southeast');
if guardar, exportar_figura(f, fullfile(dir_figs,'convergencia.pdf'), 14, 10); end

%% ========================================================================
%  4. PARTE C4: mallas y campo de la solución refinada
%  ========================================================================
n_graf = n_lista(n_lista <= 32);            % mallas a dibujar (n = 64 es
f = figure('visible','off');                % visualmente igual a n = 32)
nc = 3; nf = ceil(numel(n_graf)/nc);
for m = 1 : numel(n_graf)
    fila = ceil(m/nc); col = m - (fila-1)*nc;
    axes('Position',[(col-1)/nc + 0.01, 1 - fila/nf + 0.02, 1/nc - 0.02, 1/nf - 0.10]);
    [xn,ic] = generar_malla(prob.V,n_graf(m));
    graficar_malla(xn,ic,prob.puntos,sprintf('n = %d',n_graf(m)), ...
                   max(0.15, 0.6/sqrt(n_graf(m))));
    axis off;
end
if guardar, exportar_figura(f, fullfile(dir_figs,'mallas.pdf'), 18, 4.2*nf); end

f = figure('visible','off');
graficar_campo(sref.xnode,sref.icone,sref.PHI,prob.puntos,0:1:20);
title(sprintf('\\phi(x,y), n = %d  (isolíneas cada 1)', n_lista(end)));
xlabel('x'); ylabel('y');
if guardar, exportar_figura(f, fullfile(dir_figs,'campo.pdf'), 16, 8); end

%% ========================================================================
%  5. PARTE C5: datos para la discusión
%  ========================================================================
fprintf('\n=================== C5: malla gruesa vs. malla fina ===================\n');
% Los vértices conservan la numeración 1..5 en todas las mallas.
nom_c = {'$\phi_3$', '$\phi_4$', '$\phi(P_{Q4})$', '$\phi(P_{T3})$', ...
         '$\int_\Omega\phi\,d\Omega$', 'Calor entrante por Dirichlet', ...
         'Calor saliente por Robin (3--5)'};
vg = [s1.PHI(3); s1.PHI(4); s1.phi_puntos(1:2); s1.integral; B1.entra_dir; B1.sale_rob];
vf = [sref.PHI(3); sref.PHI(4); sref.phi_puntos(1:2); sref.integral; Bf.entra_dir; Bf.sale_rob];
for i = 1 : numel(vg)
    fprintf('  %-34s  n=1: %11.5f   n=%d: %11.5f   dif rel: %6.1f %%\n', nom_c{i}, ...
        vg(i), n_lista(end), vf(i), 100*abs(vg(i)-vf(i))/abs(vf(i)));
end

% Módulo del flujo nodal (promediado) en los vértices 1 y 5 al refinar:
% crece sin límite en el vértice 1 (singularidad) y converge lentamente en el 5.
qv = zeros(nm,2);
for m = 1 : nm
    qv(m,:) = sqrt(sum(S{m}.Qflujo([1 5],:).^2, 2))';
end
fprintf('\n  |q| nodal en vértices 1 y 5:\n');
disp([n_lista(:), qv]);

if guardar
    fid = fopen(fullfile(dir_tabs,'gruesa_vs_fina.tex'),'w');
    fprintf(fid,'%% Generado por src/main.m (C5)\n');
    fprintf(fid,'\\begin{tabular}{lccc}\n\\toprule\n');
    fprintf(fid,'Cantidad & $n=1$ & $n=%d$ & Dif. relativa \\\\\n\\midrule\n', n_lista(end));
    for i = 1 : numel(vg)
        fprintf(fid,'%s & %.4f & %.4f & %.1f\\,\\%% \\\\\n', nom_c{i}, vg(i), vf(i), ...
            100*abs(vg(i)-vf(i))/abs(vf(i)));
    end
    fprintf(fid,'\\bottomrule\n\\end{tabular}\n');
    fclose(fid);

    fid = fopen(fullfile(dir_tabs,'flujo_vertices.tex'),'w');
    fprintf(fid,'%% Generado por src/main.m (C5)\n');
    fprintf(fid,'\\begin{tabular}{rcc}\n\\toprule\n');
    fprintf(fid,'$n$ & $|\\mathbf{q}|$ en vértice 1 & $|\\mathbf{q}|$ en vértice 5 \\\\\n\\midrule\n');
    for m = 1 : nm
        fprintf(fid,'%d & %.3f & %.3f \\\\\n', n_lista(m), qv(m,1), qv(m,2));
    end
    fprintf(fid,'\\bottomrule\n\\end{tabular}\n');
    fclose(fid);
end

% Perfil de phi sobre el lado Robin 5-3 para distintas mallas
f = figure('visible','off'); hold on;
leyenda = {};
for m = 1 : nm
    if any(n_lista(m) == [1 2 4 8]) || m == nm
        L = S{m}.lados.L53;
        d = sqrt(sum((S{m}.xnode(L,:) - S{m}.xnode(L(1),:)).^2, 2));
        plot(d, S{m}.PHI(L), '.-', 'LineWidth',1.1, 'MarkerSize',10);
        leyenda{end+1} = sprintf('n = %d', n_lista(m)); %#ok<SAGROW>
    end
end
hold off; grid on; box on;
xlabel('distancia desde el vértice 5 a lo largo del lado 5-3');
ylabel('\phi');
legend(leyenda{:}, 'Location','northeast');
if guardar, exportar_figura(f, fullfile(dir_figs,'lado35.pdf'), 14, 9); end

fprintf('\nListo.\n');
