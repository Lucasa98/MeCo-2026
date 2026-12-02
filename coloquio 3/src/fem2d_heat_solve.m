function [PHI,Q] = fem2d_heat_solve(K,C,F,xnode,icone,model)
% Resolución del sistema (código de la práctica).
% En este trabajo el problema es estacionario, por lo que sólo se conserva
% esa rama (los esquemas temporales explícito/implícito de la práctica no
% se utilizan y sus archivos no se incluyen).

    if model.ts == 0 || model.ts == 1
        error('Este trabajo sólo resuelve el problema estacionario (model.ts = 2).');
    end

    % Resolución del sistema lineal de ecuaciones
    PHI = K\F;

    % Cálculo del flujo de calor (promedio nodal, q = -k grad(phi))
    [Q] = fem2d_heat_flux(xnode,icone,model,PHI);
end
