function [s, iso] = segmento(x, on, of, q, fs, modo)
% Esta funcion recorta la onda P de un latido y la corre para que su linea de base quede en cero.
% Recibe: x: la senal completa de una derivacion ya sin la deriva lenta. on, of: la muestra donde
% empieza y donde termina la P. q: la muestra donde empieza el QRS.
% modo (opcional): de donde se toma la linea isoelectrica
%   'PQ'     (por defecto) segmento PQ: entre el fin de la P y el inicio del QRS,
%            con 3 ms de margen a cada lado (mediana). Es el mismo tramo que usa el
%            detector (detectar_onda_P) para su linea isoelectrica.
%   'previa' los 30 ms que terminan 5 ms antes del inicio de la P (version anterior).
% Si el tramo elegido no existe o mide menos de 8 ms (por ejemplo, un PQ muy corto),
% se usa el otro.
% Devuelve: s: la P recortada y corrida a su linea de base. iso: el valor que se resto.
    if nargin < 6 || isempty(modo), modo = 'PQ'; end
    s = []; iso = NaN;
    if isempty(x), return, end
    N  = numel(x);                                   % largo de la senal
    on = round(on); of = round(of); q = round(q);    % redondea las marcas
    if on < 1 || of > N || of <= on, return, end     % marcas sin sentido: no se mide

    g3  = max(1, round(0.003*fs));                   % 3 ms de margen
    min_pq = round(0.008*fs);                        % tramo minimo: 8 ms
    % tramo PQ (entre el fin de la P y el inicio del QRS)
    a_pq = of + g3; b_pq = q - g3;
    hay_pq = ~isnan(q) && b_pq - a_pq >= min_pq && b_pq <= N;
    % tramo previo a la P (30 ms que terminan 5 ms antes del inicio)
    b_pr = on - round(0.005*fs); a_pr = b_pr - round(0.030*fs);
    hay_pr = a_pr >= 1;

    if strcmpi(modo, 'PQ')
        if hay_pq, iso = median(x(a_pq:b_pq));
        elseif hay_pr, iso = median(x(a_pr:b_pr));
        else, return
        end
    else
        if hay_pr, iso = median(x(a_pr:b_pr));
        elseif hay_pq, iso = median(x(a_pq:b_pq));
        else, return
        end
    end
    s = x(on:of) - iso;
end