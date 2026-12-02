function graficar_campo(xnode,icone,PHI,puntos,niveles)
% Dibuja el campo phi(x,y) interpolado sobre la malla, con isolíneas y los
% puntos de control. Los cuadriláteros se dividen en dos triángulos sólo
% para el dibujo.
    tri = icone(:,4) == -1;
    Q4 = icone(~tri,:);
    caras = [icone(tri,1:3); Q4(:,[1 2 3]); Q4(:,[1 3 4])];
    phi = full(PHI(:));

    hold on;
    patch('Vertices',xnode,'Faces',caras,'FaceVertexCData',phi, ...
          'FaceColor','interp','EdgeColor','none');

    % isolíneas: interpolación lineal sobre una grilla (el dominio es convexo)
    [Xg,Yg] = meshgrid(linspace(0,6,301), linspace(0,3,151));
    Zg = griddata(xnode(:,1),xnode(:,2),phi,Xg,Yg);
    [~,h] = contour(Xg,Yg,Zg,niveles,'k');
    set(h,'LineWidth',0.5);

    % contorno del dominio
    plot([0 4 6 4 0 0],[0 0 1 3 2 0],'k-','LineWidth',1.2);
    if ~isempty(puntos)
        plot(puntos(:,1),puntos(:,2),'wo','MarkerFaceColor','k','MarkerSize',5);
    end
    hold off;
    axis equal; axis([-0.1 6.1 -0.1 3.1]);
    try
        colormap(parula);           % MATLAB
    catch
        colormap(viridis);          % Octave (parula no está implementada)
    end
    colorbar;
    box on;
end
