function [localF] = fem2d_heat_genF(nodes,G)
% Descripción: módulo para calcular el vector de flujo térmico F para cada
% elemento, producto de la presencia de una fuente de calor G (constante)
% en dicho elemento:  F_i = int_{Omega_e} G N_i dOmega.
%
% MODIFICACIÓN respecto del código de la práctica: la versión original
% repartía G*A/nnod en partes iguales. Eso es exacto para triángulos (y para
% cuadriláteros paralelogramos, donde det(J) es constante), pero NO para un
% cuadrilátero general como el trapecio de este problema, donde det(J) varía
% con (xi,eta). Para el Q4 se integra ahora con cuadratura de Gauss 2x2, que
% es exacta: N_i*det(J) es a lo sumo de grado 2 en cada coordenada natural.

% Entrada:
% * nodes: nodos (x,y) del elemento. Los elementos admisibles son de 3 o 4 nodos.
% * G: fuente de calor (constante en el elemento).

% Salida:
% * localF: vector de flujo térmico (local).
% ----------------------------------------------------------------------

    nnod = size(nodes,1);

    if nnod == 3
        % Triángulo: int N_i dOmega = A/3 (exacto)
        A = polyarea(nodes(:,1),nodes(:,2));
        localF = G*A/3*ones(3,1);
    else
        % Cuadrángulo: cuadratura de Gauss 2x2 con pesos w = 1
        g = 1/sqrt(3);
        gp = [-g -g; g -g; g g; -g g];
        localF = zeros(4,1);
        for p = 1 : 4
            s = gp(p,1); t = gp(p,2);
            N = 0.25*[(1-s)*(1-t); (1+s)*(1-t); (1+s)*(1+t); (1-s)*(1+t)];
            dN = 0.25*[-(1-t) (1-t) (1+t) -(1+t);
                       -(1-s) -(1+s) (1+s) (1-s)];
            localF = localF + G*N*abs(det(dN*nodes));
        end
    end
end
