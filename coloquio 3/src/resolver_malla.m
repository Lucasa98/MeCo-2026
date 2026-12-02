function sol = resolver_malla(prob,n)
% Genera la malla de nivel n, arma las condiciones de contorno, resuelve con
% el MEF de la práctica (fem2d_heat) y evalúa las cantidades de interés.
%
% Entrada:
% * prob: struct con los datos del problema (ver main.m, sección 1).
% * n:    subdivisiones por lado (n = 1 es la malla gruesa).
%
% Salida: struct sol con la malla, las condiciones de contorno, la solución
% PHI, el sistema antes de Dirichlet (Ksis, Fsis), los valores en los puntos
% de control, la integral global y los tiempos de cómputo.
% ----------------------------------------------------------------------

    t0 = tic;

    % --- malla y condiciones de contorno ---
    [xnode,icone,lados] = generar_malla(prob.V,n);
    [DIR,NEU,ROB] = armar_cc(xnode,lados,prob.CC);
    PUN = zeros(0,4);                    % sin fuentes puntuales
    t_malla = toc(t0);

    % --- modelo (formato del código de la práctica) ---
    model.nnodes = size(xnode,1);
    model.nelem  = size(icone,1);
    model.kx = prob.k;
    model.ky = prob.k;
    model.c  = prob.c;
    model.G  = prob.Q*ones(model.nelem,1);
    model.ts = 2;                        % estacionario

    % --- ensamble y solución ---
    t1 = tic;
    [PHI,Qflujo,Ksis,Fsis] = fem2d_heat(xnode,icone,DIR,NEU,ROB,PUN,model);
    t_sol = toc(t1);

    % --- post-proceso ---
    t2 = tic;
    sol.n = n;
    sol.xnode = xnode; sol.icone = icone; sol.lados = lados;
    sol.DIR = DIR; sol.NEU = NEU; sol.ROB = ROB; sol.model = model;
    sol.PHI = full(PHI); sol.Qflujo = Qflujo;
    sol.Ksis = Ksis; sol.Fsis = Fsis;

    sol.puntos = prob.puntos;
    sol.phi_puntos = zeros(size(prob.puntos,1),1);
    sol.nat_puntos = zeros(size(prob.puntos,1),2);
    for k = 1 : size(prob.puntos,1)
        [sol.phi_puntos(k),~,sol.nat_puntos(k,:)] = ...
            evaluar_punto(xnode,icone,PHI,prob.puntos(k,:));
    end
    sol.integral = integral_phi(xnode,icone,PHI);
    t_post = toc(t2);

    sol.tiempos = [t_malla, t_sol, t_post];   % [malla, ensamble+solución, post]
end
