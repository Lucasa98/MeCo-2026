function I = integral_phi(xnode,icone,PHI)
% Cantidad global  I = int_Omega phi dOmega  de la solución de elementos
% finitos.
% * T3: phi lineal  ->  I_e = A_e * (phi_1+phi_2+phi_3)/3  (exacto).
% * Q4: Gauss 2x2 de phi(xi,eta)*det(J); es exacta porque phi es bilineal y
%       det(J) es (a lo sumo) bilineal en (xi,eta).
% ----------------------------------------------------------------------

    phi = full(PHI(:));
    I = 0;
    g = 1/sqrt(3);
    gp = [-g -g; g -g; g g; -g g];
    for e = 1 : size(icone,1)
        if icone(e,4) == -1
            elem = icone(e,1:3);
            X = xnode(elem,:);
            A = polyarea(X(:,1),X(:,2));
            I = I + A*mean(phi(elem));
        else
            elem = icone(e,:);
            X = xnode(elem,:);
            for k = 1 : 4
                s = gp(k,1); t = gp(k,2);
                N = 0.25*[(1-s)*(1-t), (1+s)*(1-t), (1+s)*(1+t), (1-s)*(1+t)];
                dN = 0.25*[-(1-t) (1-t) (1+t) -(1+t);
                           -(1-s) -(1+s) (1+s) (1-s)];
                I = I + (N*phi(elem))*abs(det(dN*X));
            end
        end
    end
end
