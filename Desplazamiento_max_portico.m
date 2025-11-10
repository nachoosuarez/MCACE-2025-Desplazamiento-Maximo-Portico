% porticoNuevo.m
% Análisis de pórtico completo sometido a carga de viento horizontal

%% PARÁMETROS DE MATERIALES
E = 3e10; % N/m^2

%% GEOMETRÍA
H2 = 3.1;
H3 = 2.6;
num_pisos = 7;
nodos_por_columna = num_pisos + 1; % 8 nodos
altura_total = H2 + H3*(num_pisos - 1);

L = [0, 6.0, 12.4, 19.8, 25.9]; % Coordenadas X de columnas
Z = zeros(1, nodos_por_columna);
Z(1) = 0;
Z(2) = H2;
Z(3:end) = H2 + H3*(1:(nodos_por_columna-2));

%% GENERACIÓN DE NODOS
Mcoord = [];
for x = L
    for z = Z
        Mcoord = [Mcoord; x, z];
    end
end
num_nodos = size(Mcoord,1);

%% GENERACIÓN DE ELEMENTOS
Mconect = [];
A = [];
I = [];
b = [];
h = [];

% PILARES (verticales)
for col = 1:5
    for piso = 1:nodos_por_columna-1
        n1 = (col-1)*nodos_por_columna + piso;
        n2 = n1 + 1;
        Mconect = [Mconect; n1 n2];
        if any(col == [1,3,5])
            base = 0.30; altura = 1.50;
        else
            base = 0.25; altura = 0.25;
        end
        b = [b, base]; h = [h, altura];
        A = [A, base*altura];
        I = [I, base*altura^3/12];
    end
end

% VIGAS (horizontales)
for piso = 2:nodos_por_columna
    for col = 1:4
        n1 = (col-1)*nodos_por_columna + piso;
        n2 = n1 + nodos_por_columna;
        Mconect = [Mconect; n1 n2];
        base = 0.25; altura = 0.40;
        b = [b, base]; h = [h, altura];
        A = [A, base*altura];
        I = [I, base*altura^3/12];
    end
end

%% MATRIZ DE RIGIDEZ GLOBAL
KG = zeros(3*num_nodos);
for elem = 1:size(Mconect,1)
    Ni = Mconect(elem,1);
    Nf = Mconect(elem,2);

    Xi = Mcoord(Ni,1); Zi = Mcoord(Ni,2);
    Xf = Mcoord(Nf,1); Zf = Mcoord(Nf,2);

    dx = Xf - Xi;
    dz = Zf - Zi;
    L_elem = sqrt(dx^2 + dz^2);
    
    gdl = [3*Ni-2 3*Ni-1 3*Ni 3*Nf-2 3*Nf-1 3*Nf];

    c = dx/L_elem;
    s = dz/L_elem;

    T = [ c -s 0; s c 0; 0 0 1];
    R = blkdiag(T, T);

    AEI = E*I(elem);
    AEA = E*A(elem);

    Kloc = [AEA/L_elem 0 0 -AEA/L_elem 0 0;
            0 12*AEI/L_elem^3 6*AEI/L_elem^2 0 -12*AEI/L_elem^3 6*AEI/L_elem^2;
            0 6*AEI/L_elem^2 4*AEI/L_elem 0 -6*AEI/L_elem^2 2*AEI/L_elem;
            -AEA/L_elem 0 0 AEA/L_elem 0 0;
            0 -12*AEI/L_elem^3 -6*AEI/L_elem^2 0 12*AEI/L_elem^3 -6*AEI/L_elem^2;
            0 6*AEI/L_elem^2 2*AEI/L_elem 0 -6*AEI/L_elem^2 4*AEI/L_elem];

    KG(gdl,gdl) = KG(gdl,gdl) + R*Kloc*R';
end

%% CARGAS DE VIENTO (qv = q * (z - H2) / (6*H3), nula si z <= H2)
q = 14000; H3 = 2.6;
F = zeros(3*num_nodos,1);
columna_izq = 1;
for i = 1:nodos_por_columna-1
    n1 = (columna_izq-1)*nodos_por_columna + i;
    n2 = n1 + 1;
    z1 = Mcoord(n1,2);
    z2 = Mcoord(n2,2);
    l = z2 - z1;
    % altura relativa sobre H2 (no negativa)
    z1_rel = max(0, z1 - H2);
    z2_rel = max(0, z2 - H2);
    qv1 = q * z1_rel / (6*H3);
    qv2 = q * z2_rel / (6*H3);
    % Carga horizontal sobre elemento pilar
    F(3*n1 -2) = F(3*n1 -2) + qv1*l/2;
    F(3*n1)     = F(3*n1)     + qv1*l^2/12;
    F(3*n2 -2) = F(3*n2 -2) + qv2*l/2;
    F(3*n2)     = F(3*n2)     - qv2*l^2/12;
end

%% CONDICIONES DE BORDE (empotrado en la base de cada columna)
gdlfijos = [];
for i = 0:4
    nodo = i*nodos_por_columna + 1;
    gdlfijos = [gdlfijos, 3*nodo-2, 3*nodo-1, 3*nodo];
end

%% RESOLUCIÓN
all_gdl = 1:3*num_nodos;
gdllibres = setdiff(all_gdl, gdlfijos);

Kred = KG(gdllibres, gdllibres);
Fred = F(gdllibres);

U = zeros(3*num_nodos,1);
U(gdllibres) = Kred\Fred;

%% DESPLAZAMIENTO MÁXIMO EN X (en mm)
Ux = U(1:3:end);
[max_disp, id] = max(abs(Ux));
max_disp_mm = max_disp * 1000;

fprintf("\nDesplazamiento máximo horizontal: %.2f mm en nodo %d\n", max_disp_mm, id);


