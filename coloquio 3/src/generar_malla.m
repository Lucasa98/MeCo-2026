function [xnode,icone,lados] = generar_malla(V,n)
% Genera la malla del dominio poligonal 1-2-5-3-4 subdividiendo:
%   * el cuadrilátero Q4 (1,2,3,4) en n x n cuadriláteros, uniformes en las
%     coordenadas naturales (xi,eta) del Q4 "padre";
%   * el triángulo T3 (2,5,3) en n^2 triángulos, uniformes en (r,s).
% Ambas subdivisiones parten el lado común 2-3 en n segmentos iguales, por
% lo que la malla resultante es conforme.
%
% Los nodos se renumeran de modo que los 5 vértices del problema tengan
% SIEMPRE los números 1..5 (para n = 1 se recupera exactamente la "Malla 1"
% de la consigna: Q4 = [1 2 3 4], T3 = [2 5 3]).
%
% Entrada:
% * V: coordenadas de los vértices [x y] en el orden 1..5 de la consigna.
% * n: número de subdivisiones por lado.
%
% Salida:
% * xnode: [nnodes x 2] coordenadas nodales.
% * icone: [nelem x 4] conectividad, antihoraria; en triángulos la 4ta
%          columna vale -1 (convención del código de la práctica).
% * lados: struct con los nodos (ordenados) sobre cada lado del contorno:
%          L12, L25, L53, L43, L14 y el lado interno común L23.
% ----------------------------------------------------------------------

    P1 = V(1,:); P2 = V(2,:); P3 = V(3,:); P4 = V(4,:); P5 = V(5,:);

    % ---------- Nodos del Q4: (i,j) con i,j = 0..n ----------
    % i recorre xi (de 1-4 hacia 2-3), j recorre eta (de 1-2 hacia 4-3)
    nq = (n+1)^2;
    xq = zeros(nq,2);
    idq = zeros(n+1,n+1);                 % idq(i+1,j+1) -> número de nodo
    cont = 0;
    for j = 0 : n
        for i = 0 : n
            xi  = -1 + 2*i/n;
            eta = -1 + 2*j/n;
            N = 0.25*[(1-xi)*(1-eta), (1+xi)*(1-eta), (1+xi)*(1+eta), (1-xi)*(1+eta)];
            cont = cont + 1;
            xq(cont,:) = N*[P1; P2; P3; P4];
            idq(i+1,j+1) = cont;
        end
    end

    % ---------- Nodos del T3: (i,j) con i+j <= n ----------
    % x = P2 + (i/n)(P5-P2) + (j/n)(P3-P2), es decir r = i/n, s = j/n.
    % Los nodos con i = 0 están sobre el lado 2-3 y ya existen en el Q4.
    idt = zeros(n+1,n+1);
    xt = zeros(n*(n+1)/2,2);
    ct = 0;
    for j = 0 : n
        idt(1,j+1) = idq(n+1,j+1);        % nodo compartido del lado 2-3
    end
    for i = 1 : n
        for j = 0 : n-i
            ct = ct + 1;
            xt(ct,:) = P2 + (i/n)*(P5-P2) + (j/n)*(P3-P2);
            idt(i+1,j+1) = nq + ct;
        end
    end
    xnode = [xq; xt];

    % ---------- Elementos ----------
    icone = zeros(n^2 + n^2, 4);
    e = 0;
    for j = 0 : n-1
        for i = 0 : n-1
            e = e + 1;
            icone(e,:) = [idq(i+1,j+1), idq(i+2,j+1), idq(i+2,j+2), idq(i+1,j+2)];
        end
    end
    for j = 0 : n-1
        for i = 0 : n-1-j
            e = e + 1;                    % triángulo "hacia arriba"
            icone(e,:) = [idt(i+1,j+1), idt(i+2,j+1), idt(i+1,j+2), -1];
            if i + j <= n-2
                e = e + 1;                % triángulo "invertido"
                icone(e,:) = [idt(i+2,j+1), idt(i+2,j+2), idt(i+1,j+2), -1];
            end
        end
    end

    % ---------- Nodos sobre cada lado (antes de renumerar) ----------
    lados.L12 = idq(:,1)';                % xi de -1 a 1, eta = -1
    lados.L43 = idq(:,n+1)';              % eta = 1, de 4 a 3
    lados.L14 = idq(1,:);                 % xi = -1, de 1 a 4
    lados.L23 = idq(n+1,:);               % lado común, de 2 a 3
    lados.L25 = idt(:,1)';                % s = 0, de 2 a 5
    lados.L53 = zeros(1,n+1);             % r + s = 1, de 5 a 3
    for j = 0 : n
        lados.L53(j+1) = idt(n-j+1,j+1);
    end

    % ---------- Renumeración: vértices 1..5 primero ----------
    vert = [idq(1,1), idq(n+1,1), idq(n+1,n+1), idq(1,n+1), idt(n+1,1)];
    nn = size(xnode,1);
    resto = setdiff(1:nn, vert);
    orden = [vert, resto];                % orden(nuevo) = viejo
    nuevo = zeros(nn,1);
    nuevo(orden) = 1:nn;                  % nuevo(viejo) = nuevo

    xnode = xnode(orden,:);
    tri = icone(:,4) == -1;
    icone(:,1:3) = nuevo(icone(:,1:3));
    icone(~tri,4) = nuevo(icone(~tri,4));
    campos = fieldnames(lados);
    for k = 1 : numel(campos)
        lados.(campos{k}) = nuevo(lados.(campos{k}))';
    end
end
