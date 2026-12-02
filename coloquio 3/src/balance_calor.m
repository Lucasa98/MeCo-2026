function B = balance_calor(xnode,icone,PHI,Ksis,Fsis,DIR,NEU,ROB,model,mostrar)
% Reacciones en los nodos Dirichlet y balance global de calor.
%
% Reacciones: con el sistema completo (antes de imponer Dirichlet),
%     R = Ksis*PHI - Fsis,
% en los nodos libres R = 0 y en un nodo Dirichlet i
%     R_i = - int_{Gamma_D} N_i q_n dGamma,    q_n = -k dphi/dn,
% es decir, R_i es el calor que ENTRA al dominio a través del nodo i.
%
% Balance (todas las cantidades positivas en el sentido indicado):
%   generado (int Q) + entrante por Dirichlet (sum R)
%       = consumido por reacción (c int phi) + saliente Neumann + saliente Robin
% El MEF de Galerkin con matrices consistentes lo cumple a precisión de máquina.
% ----------------------------------------------------------------------

    if nargin < 10, mostrar = true; end
    phi = full(PHI(:));

    R = full(Ksis*PHI - Fsis);
    B.R = R(DIR(:,1));                          % reacciones nodales
    B.entra_dir = sum(B.R);

    B.generado = 0;
    for e = 1 : size(icone,1)
        if icone(e,4) == -1, elem = icone(e,1:3); else, elem = icone(e,:); end
        B.generado = B.generado + model.G(e)*polyarea(xnode(elem,1),xnode(elem,2));
    end

    B.reaccion = model.c*integral_phi(xnode,icone,phi);

    B.sale_neu = 0;
    for i = 1 : size(NEU,1)
        L = norm(xnode(NEU(i,1),:) - xnode(NEU(i,2),:));
        B.sale_neu = B.sale_neu + NEU(i,3)*L;
    end

    B.sale_rob = 0;
    for i = 1 : size(ROB,1)
        L = norm(xnode(ROB(i,1),:) - xnode(ROB(i,2),:));
        phim = mean(phi(ROB(i,1:2)));          % exacto: phi lineal en el lado
        B.sale_rob = B.sale_rob + ROB(i,3)*L*(phim - ROB(i,4));
    end

    B.residuo = (B.generado + B.entra_dir) - (B.reaccion + B.sale_neu + B.sale_rob);

    if mostrar
        fprintf('  Balance de calor:\n');
        fprintf('    generado  int Q dOmega          = %12.6f\n', B.generado);
        fprintf('    entra por Dirichlet (sum R)     = %12.6f\n', B.entra_dir);
        fprintf('    reacción  c int phi dOmega      = %12.6f\n', B.reaccion);
        fprintf('    sale por Neumann                = %12.6f\n', B.sale_neu);
        fprintf('    sale por Robin                  = %12.6f\n', B.sale_rob);
        fprintf('    residuo (entra - sale)          = %12.3e\n', B.residuo);
    end
end
