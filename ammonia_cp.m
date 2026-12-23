function Cp = ammonia_cp(T)
% NIST ideal-gas heat capacities [J/(mol K)], T [K]
% Output order: NH3, N2, H2

cNH3 = [19.99563 49.77119 -15.37599 1.921168 0.189174];          % 298-1400 K
cN2  = [19.50583 19.88705 -8.598535 1.369784 0.527601];          % 500-2000 K
cH2  = [33.066178 -11.363417 11.432816 -2.772874 -0.158558];     % 298-1000 K

Cp = [cp_value(T,cNH3); cp_value(T,cN2); cp_value(T,cH2)];

end

function Cp = cp_value(T,c)
t = T/1000;
Cp = c(1) + c(2)*t + c(3)*t^2 + c(4)*t^3 + c(5)/t^2;
end
