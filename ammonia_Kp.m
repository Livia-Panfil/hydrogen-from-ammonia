function [Kp, dHrxn] = ammonia_Kp(T)
% Equilibrium constant for 2 NH3 <-> N2 + 3 H2.
% T       temperature [K]
% Kp      dimensionless equilibrium constant, standard state = 1 bar
% dHrxn   standard reaction enthalpy [kJ mol^-1 reaction]

% Thermodynamic properties calculated from NIST Shomate equations.

if ~isscalar(T) || ~isfinite(T) || T < 500 || T > 1000
    error('ammonia_Kp:TemperatureRange','T must be a finite scalar between 500 and 1000 K.');
end

R = 8.314;  % [J mol^-1 K^-1]

% Coefficient order: [A B C D E F G H]
cNH3 = [19.99563, 49.77119, -15.37599, 1.921168, 0.189174, -53.30667, 203.8591, -45.89806];   % NH3(g), 298-1400 K
cN2  = [19.50583, 19.88705, -8.598535, 1.369784, 0.527601, -4.935202, 212.3900, 0];           % N2(g), 500-2000 K
cH2  = [33.066178, -11.363417, 11.432816, -2.772874, -0.158558, -9.980797, 172.707974, 0];    % H2(g), 298-1000 K

[hNH3, sNH3] = shomateHS(T, cNH3);
[hN2,  sN2]  = shomateHS(T, cN2);
[hH2,  sH2]  = shomateHS(T, cH2);

nu = [-2, 1, 3];  % species: NH3, N2, H2
h = [hNH3, hN2, hH2];
s = [sNH3, sN2, sH2];

dHrxn = sum(nu .* h);                % [kJ/mol]
dSrxn = sum(nu .* s);                % [J/(mol K)]
dGrxn = dHrxn - T*dSrxn/1000;        % [kJ/mol]
Kp = exp(-dGrxn*1000/(R*T));

end

function [h, s] = shomateHS(T, c)
% Standard-state enthalpy and entropy from one Shomate coefficient set.
% h is returned in kJ/mol and includes the 298.15 K formation enthalpy.
% s is returned in J/(mol K).

t = T/1000;
A = c(1); 
B = c(2); 
C = c(3); 
D = c(4);
E = c(5); 
F = c(6); 
G = c(7); 
Hf298 = c(8);

hIncrement = A*t + B*t^2/2 + C*t^3/3 + D*t^4/4 - E/t + F - Hf298;
h = Hf298 + hIncrement;

s = A*log(t) + B*t + C*t^2/2 + D*t^3/3 - E/(2*t^2) + G;

end
