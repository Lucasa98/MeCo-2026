function [DIR,NEU,ROB] = armar_cc(xnode,lados,CC)
% Arma las matrices de condiciones de contorno con el formato del código de
% la práctica a partir de una tabla de condiciones por lado.
%
% Entrada:
% * xnode: coordenadas nodales.
% * lados: struct de generar_malla (nodos ordenados sobre cada lado).
% * CC: cell array, una fila por lado:  {'L12', 'DIR', f}
%       - 'DIR': f es un function handle f(x,y) con el valor prescripto.
%       - 'NEU': f es el flujo prescripto q = -k dphi/dn (escalar).
%       - 'ROB': f = [h phi_inf]   (-k dphi/dn = h (phi - phi_inf)).
%
% Salida (formato de la práctica):
% * DIR: [nodo, valor]
% * NEU: [nodo1, nodo2, q]
% * ROB: [nodo1, nodo2, h, phi_inf]
% ----------------------------------------------------------------------

    DIR = zeros(0,2); NEU = zeros(0,3); ROB = zeros(0,4);

    for k = 1 : size(CC,1)
        nodos = lados.(CC{k,1});
        tipo = upper(CC{k,2});
        par = CC{k,3};
        a = nodos(1:end-1)'; b = nodos(2:end)';     % segmentos del lado
        switch tipo
            case 'DIR'
                val = par(xnode(nodos,1), xnode(nodos,2));
                DIR = [DIR; nodos(:), val(:)]; %#ok<AGROW>
            case 'NEU'
                if par ~= 0                         % q = 0 no aporta nada
                    NEU = [NEU; a, b, par*ones(size(a))]; %#ok<AGROW>
                end
            case 'ROB'
                ROB = [ROB; a, b, par(1)*ones(size(a)), par(2)*ones(size(a))]; %#ok<AGROW>
            otherwise
                error('Tipo de condición desconocido: %s', tipo);
        end
    end

    % Un nodo compartido por dos lados Dirichlet (p.ej. el vértice 2) aparece
    % dos veces: se conserva una sola fila y se verifica la compatibilidad.
    [nod, idx] = unique(DIR(:,1), 'first');
    for k = 1 : numel(nod)
        v = DIR(DIR(:,1) == nod(k), 2);
        if max(abs(v - v(1))) > 1e-12
            warning('Valores Dirichlet incompatibles en el nodo %d.', nod(k));
        end
    end
    DIR = DIR(idx,:);
end
