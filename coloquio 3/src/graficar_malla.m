function graficar_malla(xnode,icone,puntos,titulo,lw)
% Dibuja la malla (Q4 en azul, T3 en rojo) en los ejes actuales y marca los
% puntos de control. lw: espesor de línea (opcional).
    if nargin < 5, lw = 0.5; end
    tri = icone(:,4) == -1;
    hold on;
    patch('Vertices',xnode,'Faces',icone(~tri,:), ...
          'FaceColor',[0.85 0.89 1.0],'EdgeColor',[0.1 0.2 0.6],'LineWidth',lw);
    patch('Vertices',xnode,'Faces',icone(tri,1:3), ...
          'FaceColor',[1.0 0.87 0.87],'EdgeColor',[0.6 0.1 0.1],'LineWidth',lw);
    plot([0 4 6 4 0 0],[0 0 1 3 2 0],'k-','LineWidth',1.0);
    if ~isempty(puntos)
        plot(puntos(:,1),puntos(:,2),'ko','MarkerFaceColor','y','MarkerSize',4);
    end
    hold off;
    axis equal; axis([-0.1 6.1 -0.1 3.1]);
    if nargin > 3 && ~isempty(titulo), title(titulo); end
end
