function exportar_figura(f,ruta,ancho,alto)
% Guarda la figura f en PDF (vectorial) con tamaño ancho x alto [cm].
% Si la variable de entorno FIG_PNG_DIR está definida, guarda además una
% copia PNG en esa carpeta (útil para revisar las figuras rápidamente).
    set(f,'PaperUnits','centimeters');
    set(f,'PaperOrientation','portrait');
    set(f,'PaperSize',[ancho alto] + 1e-6);   % margen ínfimo: evita un falso
                                              % aviso de recorte por redondeo
    set(f,'PaperPositionMode','manual');
    set(f,'PaperPosition',[0 0 ancho alto]);
    print(f,ruta,'-dpdf');

    dpng = getenv('FIG_PNG_DIR');
    if ~isempty(dpng)
        [~,nombre] = fileparts(ruta);
        print(f,fullfile(dpng,[nombre '.png']),'-dpng','-r110');
    end
end
