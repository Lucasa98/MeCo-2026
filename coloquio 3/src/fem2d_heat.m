function [PHI,Q,Ksis,Fsis] = fem2d_heat(xnode,icone,DIR,NEU,ROB,PUN,model)
% Rutina principal del MEF 2D (código de la práctica).
%
% MODIFICACIÓN: además de la solución PHI y el flujo nodal Q, devuelve la
% matriz y el vector del sistema ANTES de imponer Dirichlet (Ksis, Fsis).
% Con ellos se obtienen las reacciones en los nodos Dirichlet,
%     R = Ksis*PHI - Fsis,
% y se verifica el balance de calor (ver balance_calor.m).

    % Inicialización de las variables principales del Sistema
    [K,C,F] = fem2d_heat_initialize(model.nnodes);

    % Ensamble de las matrices y vectores del sitema (K = K_difusion + c*C)
    [K,C,F] = fem2d_heat_gen_system(K,C,F,xnode,icone,model);

    % Ensamble de nodos frontera Neumann
    [F] = fem2d_heat_neumann(F,NEU,xnode);

    % Ensamble de nodos frontera Robin
    [K,F] = fem2d_heat_robin(K,F,ROB,xnode);

    % Ensamble de nodos con fuentes puntuales
    [F] = fem2d_heat_pcond(F,xnode,icone,PUN);

    % Sistema completo, antes de imponer Dirichlet (para reacciones/balance)
    Ksis = K;
    Fsis = F;

    % Ensamble de nodos frontera Dirichlet
    [K,F] = fem2d_heat_dirichlet(K,F,DIR);

    % Resolución del sistema lineal de ecuaciones
    [PHI,Q] = fem2d_heat_solve(K,C,F,xnode,icone,model);
end
