function y = quitar_linea_base(x, fs)
% QUITAR_LINEA_BASE  Igual que en delinear_P.m: medianas en cascada de 200 y 600 ms.
    lb = movmedian(x, 2*floor(0.100*fs)+1); %   % mediana móvil de ~200 ms
    lb = movmedian(lb, 2*floor(0.300*fs)+1); % % mediana móvil de ~600 ms sobre la anterior
    y  = x - lb;  % señal menos la línea de base
end
% Primera mediana móvil (~200 ms): Recorre la señal con una ventana de 200 ms y en cada punto se queda con la mediana. Como la P (~110 ms)
% y el QRS (~100 ms)son más cortos que la ventana, la mediana los “ignora”.
% Segunda mediana móvil (~600 ms) sobre ese resultado: Hace lo mismo con una ventana más larga, para borrar también la onda T, que es más 
% ancha. Lo que queda, lb, es solo la deriva lenta: el “piso” que sube y baja con la respiración o el movimiento.