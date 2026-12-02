function [val,e,nat,N] = evaluar_punto(xnode,icone,PHI,p)
% Evalúa la solución de elementos finitos en un punto p = [x y]
% interpolando con las funciones de forma:  phi(p) = sum_i N_i(p) phi_i.
%
% Busca el elemento que contiene al punto y obtiene sus coordenadas
% naturales: (r,s) en triángulos (sistema lineal 2x2) y (xi,eta) en
% cuadriláteros (mapeo inverso del bilineal resuelto por Newton-Raphson).
% Si el punto cae sobre un lado compartido, se toma el primer elemento
% encontrado (la solución es continua, el valor es el mismo).
%
% Salida:
% * val: valor interpolado.
% * e:   elemento que contiene al punto.
% * nat: coordenadas naturales [r s] (T3) o [xi eta] (Q4).
% * N:   funciones de forma evaluadas en el punto.
% ----------------------------------------------------------------------

    tol = 1e-10;
    for e = 1 : size(icone,1)
        if icone(e,4) == -1
            elem = icone(e,1:3);
        else
            elem = icone(e,:);
        end
        X = xnode(elem,:);
        % descarte rápido por caja envolvente
        if any(p < min(X,[],1) - tol) || any(p > max(X,[],1) + tol)
            continue;
        end

        if numel(elem) == 3
            % x = x1 + r (x2-x1) + s (x3-x1)
            nat = ([X(2,:)-X(1,:); X(3,:)-X(1,:)]' \ (p - X(1,:))')';
            r = nat(1); s = nat(2);
            if r >= -tol && s >= -tol && r + s <= 1 + tol
                N = [1-r-s; r; s];
                val = N'*full(PHI(elem));
                return;
            end
        else
            nat = mapeo_inverso_q4(X,p);
            if all(abs(nat) <= 1 + tol)
                xi = nat(1); eta = nat(2);
                N = 0.25*[(1-xi)*(1-eta); (1+xi)*(1-eta); (1+xi)*(1+eta); (1-xi)*(1+eta)];
                val = N'*full(PHI(elem));
                return;
            end
        end
    end
    error('El punto (%g, %g) no pertenece a ningún elemento.', p(1), p(2));
end

function nat = mapeo_inverso_q4(X,p)
% Resuelve x(xi,eta) = p por Newton-Raphson partiendo del centro del
% elemento. Para cuadriláteros convexos converge en pocas iteraciones.
% (En la teoría se presenta también la solución cerrada de Hua, implementada
% en fem2d_heat_blerp.m; aquí se usa Newton por robustez cuando el punto
% cae justo sobre un lado del elemento.)
    nat = [0 0];
    for it = 1 : 30
        xi = nat(1); eta = nat(2);
        N  = 0.25*[(1-xi)*(1-eta), (1+xi)*(1-eta), (1+xi)*(1+eta), (1-xi)*(1+eta)];
        dN = 0.25*[-(1-eta) (1-eta) (1+eta) -(1+eta);
                   -(1-xi) -(1+xi) (1+xi) (1-xi)];
        res = N*X - p;                 % residuo en (x,y)
        J = dN*X;                      % J = [dx/dxi dy/dxi; dx/deta dy/deta]
        dnat = -(J' \ res')';
        nat = nat + dnat;
        if norm(dnat) < 1e-14
            break;
        end
    end
end
