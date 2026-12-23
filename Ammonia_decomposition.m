% Ammonia decomposition for Hydrogen Production
% Subject: Industrial Reactors
% Panfil Livia-Maria, Niurka Patricio

% Reaction: 2 NH3 <-> N2 + 3 H2

clear
close all
clc

R = 8.314;            % gas constant [J/(mol K)]

%% Equilibrium constant vs temperature (Figure 1)

% Standard pressure p0 = 1 bar
% T range = 400 - 700 °C

T_C = 400:50:700;          % temperature [°C]
T   = T_C + 273.15;        % temperature [K]

% Kp from NIST data (function ammonia_Kp)
Kp = zeros(size(T));
for i = 1:length(T)
    Kp(i) = ammonia_Kp(T(i));
end

% Kp from the Gibbs-energy fit of Realpe et al. (2024)
dG_fit = 95117 - 193.67*T - 0.035293*T.^2 + 9.22e-6*T.^3;   % [J/mol]
Kp_fit = exp(-dG_fit./(R*T));

% Kp at 450 °C
Kp450 = Kp(T_C == 450);
Kp450_fit = Kp_fit(T_C == 450);

% Relative difference between the fit and NIST: 100*(Kp_fit/Kp_NIST - 1)
diff_pct = 100*(Kp_fit./Kp - 1);
fprintf('Kp from the paper fit compared with NIST (how much higher, in %%):\n')
fprintf('%5.0f °C: %+.1f %%\n', [T_C; diff_pct])

fprintf('Kp at 450 °C: NIST = %.3g, fit = %.3g\n', Kp450, Kp450_fit)

figure('Name', 'Figure 1: Equilibrium constant vs temperature', 'NumberTitle', 'off')
semilogy(T_C, Kp, 'o-', T_C, Kp_fit, 's--', 'LineWidth', 1.5)
xlabel('Temperature [°C]')
ylabel('Equilibrium constant, K_p [-]')
legend('NIST', 'Paper fit', 'Location', 'northwest')
grid on

%% Equilibrium conversion for a pure NH3 feed (Figure 2)

% Equilibrium:   psi*Q = Kp
% Q = 27*X^4/(16*(1-X^2)^2) * P^2
% psi = phiN2*phiH2^3/phiNH3^2   (psi = 1 without fugacity)

% Effect of pressure at 450 °C

P = [1 5 10 15 20 25 30 35 40];     % [bar]

% Fugacity coefficients at 450 °C (Aspen Plus, Peng-Robinson, PHIMX)
phi_NH3 = [1.00036 1.00174 1.00333 1.00480 1.00615 1.00738 1.00852 1.00955 1.01050];
phi_N2  = [1.00038 1.00191 1.00380 1.00567 1.00753 1.00937 1.01120 1.01302 1.01484];
phi_H2  = [1.00023 1.00117 1.00235 1.00355 1.00476 1.00599 1.00724 1.00851 1.00979];
psi_P = phi_N2.*phi_H2.^3./phi_NH3.^2;

X_P     = 1./sqrt(1 + P/4.*sqrt(27/Kp450));          % without fugacity
X_P_fug = 1./sqrt(1 + P/4.*sqrt(27*psi_P/Kp450));    % with fugacity

fprintf('\nEquilibrium conversion at 450 °C\n')
fprintf('%10s %8s %15s %15s\n', 'P [bar]', 'psi', 'X without [%]', 'X with [%]')
fprintf('%10.0f %8.4f %15.3f %15.3f\n', [P; psi_P; 100*X_P; 100*X_P_fug])

figure('Name', 'Figure 2: Equilibrium conversion vs pressure (fugacity)', 'NumberTitle', 'off')
plot(P, 100*X_P, 'o-', P, 100*X_P_fug, 's--', 'LineWidth', 1.5)
xlabel('Pressure [bar]')
ylabel('Equilibrium NH_3 conversion [%]')
legend('Without fugacity', 'With fugacity', 'Location', 'southwest')
grid on

%% Effect of temperature at 40 bar (Figure 3)

% Fugacity coefficients at 40 bar, T = 400:50:700 °C (Aspen Plus)

phi_NH3_T = [1.00605 1.01050 1.01253 1.01333 1.01353 1.01341 1.01313];
phi_N2_T  = [1.01506 1.01484 1.01445 1.01393 1.01337 1.01279 1.01223];
phi_H2_T  = [1.01129 1.00979 1.00886 1.00816 1.00758 1.00709 1.00665];
psi_T = phi_N2_T.*phi_H2_T.^3./phi_NH3_T.^2;

X_T     = 1./sqrt(1 + 40/4*sqrt(27./Kp));               % without fugacity
X_T_fug = 1./sqrt(1 + 40/4*sqrt(27*psi_T./Kp));         % with fugacity

fprintf('\nEquilibrium conversion at 40 bar\n')
fprintf('%10s %8s %15s %15s\n', 'T [°C]', 'psi', 'X without [%]', 'X with [%]')
fprintf('%10.0f %8.4f %15.3f %15.3f\n', [T_C; psi_T; 100*X_T; 100*X_T_fug])

figure('Name', 'Figure 3: Equilibrium conversion vs temperature (fugacity)', 'NumberTitle', 'off')
plot(T_C, 100*X_T, 'o-', T_C, 100*X_T_fug, 's--', 'LineWidth', 1.5)
xlabel('Temperature [°C]')
ylabel('Equilibrium NH_3 conversion [%]')
legend('Without fugacity', 'With fugacity', 'Location', 'southeast')
grid on

%% Equilibrium conversion vs temperature and pressure (Figure 4,5), ideal gas

T_eq = 250:5:700;                  % [°C]
P_eq = 1:40;                       % [bar]

Kp_eq = zeros(length(T_eq), 1);
for i = 1:length(T_eq)
    Kp_eq(i) = ammonia_Kp(T_eq(i) + 273.15);
end

X_eq = 1./sqrt(1 + P_eq/4.*sqrt(27./Kp_eq));

fprintf('\n1 bar: X_eq >= 99 %% from %g °C\n', T_eq(find(X_eq(:,1) >= 0.99, 1)))
fprintf('40 bar, 700 °C: X_eq = %.1f %%\n', 100*X_eq(end, 40))

P_show = [1 10 20 40];             % [bar]
T_show = [250 350 450 550];        % [°C]

figure('Name', 'Figures 4-5: Ideal-gas equilibrium conversion', 'NumberTitle', 'off')
subplot(1,2,1)
plot(T_eq, 100*X_eq(:, P_show), 'LineWidth', 1.5)
xlabel('Temperature [°C]')
ylabel('Equilibrium NH_3 conversion [%]')
title('Effect of temperature')
legend('1 bar', '10 bar', '20 bar', '40 bar', 'Location', 'southeast')
xlim([250 700])
ylim([0 100])
grid on

subplot(1,2,2)
plot(P_eq, 100*X_eq(ismember(T_eq, T_show), :)', 'LineWidth', 1.5)
xlabel('Pressure [bar]')
ylabel('Equilibrium NH_3 conversion [%]')
title('Effect of pressure')
legend('250 °C', '350 °C', '450 °C', '550 °C', 'Location', 'southwest')
xlim([0 40])
ylim([0 100])
grid on

%% PFR model: one tube of the industrial cracker
% Steady state, plug flow, constant pressure, pure NH3 feed
% The balances are in the function pfr at the end of the file

mdotNH3_0 = 120;   % NH3 feed per tube [kg/h]
M_NH3 = 17.031;    % [g/mol]
nNH3_0 = mdotNH3_0*1000/M_NH3/3600;      % NH3 feed per tube [mol/s]
L  = 12.6;                      % tube length [m]
Wcat = 1300*(1 - 0.40)*pi*0.1016^2/4*L;   % catalyst in one tube [kg] = rho_pellet*(1-eps_b)*(pi*D^2/4)*L
fprintf('\nCatalyst in one tube: %.1f kg\n', Wcat)

% Base case
Ptot = 1;                       % pressure [bar]
T0   = 450 + 273.15;            % feed temperature [K]
Tw   = 450 + 273.15;            % wall temperature [K]
U    = 450;                     % heat-transfer coefficient [W/(m2 K)]

y0    = [nNH3_0; 0; 0; T0];         % inlet: [n_NH3; n_N2; n_H2; T]
zspan = linspace(0, L, 200);    % positions along the tube [m]
opts  = odeset('RelTol', 1e-6, 'AbsTol', 1e-9);

%% Gas temperature profiles at a fixed 450 °C wall (Figure 6)

T_feed = [400 425 450];          % feed temperatures [°C]

fprintf('\nWall fixed at 450 °C, 1 bar\n')
fprintf('%12s %14s %14s %12s\n', 'Feed [°C]', 'Min T [°C]', 'Out T [°C]', 'X out [%]')

figure('Name', 'Figure 6: Gas temperature profiles', 'NumberTitle', 'off')
hold on
for i = 1:length(T_feed)
    [z, y] = ode15s(@(z,y) pfr(z, y, Ptot, Tw, U), zspan, [nNH3_0; 0; 0; T_feed(i)+273.15], opts);
    Tgas = y(:,4) - 273.15;          % [°C]
    X = 1 - y(end,1)/nNH3_0;         % outlet conversion [-]

    plot(z, Tgas, 'LineWidth', 1.5)
    fprintf('%12.0f %14.1f %14.1f %12.1f\n', T_feed(i), min(Tgas), Tgas(end), 100*X)
end
plot([0 L], [450 450], '--', 'LineWidth', 1.2)
hold off
xlabel('Axial position [m]')
ylabel('Gas temperature [°C]')
legend('Feed 400 °C', 'Feed 425 °C', 'Feed 450 °C', 'Wall 450 °C', 'Location', 'southeast')
xlim([0 L])
ylim([380 455])
grid on

%% Concentration profiles at 1, 20 and 40 bar (Figure 7)

P_cases = [1 20 40];

fprintf('\nP [bar]    y_NH3    y_N2     y_H2    X out [%%]\n');

figure('Name', 'Figure 7: Mole fraction profiles', 'NumberTitle', 'off')
for i = 1:numel(P_cases)
    [z, y] = ode15s(@(z,y) pfr(z, y, P_cases(i), Tw, U), zspan, y0, opts);
    n = y(:,1:3);                  %  NH3, N2, H2
    moleFrac = n ./ sum(n,2);
    X = 1 - n(end,1)/nNH3_0;

    subplot(1,3,i)
    h = plot(z, moleFrac, 'LineWidth', 1.5);
    h(3).Color = [0.47 0.67 0.19];
    xlabel('Axial position [m]')
    ylabel('Mole fraction')
    title(sprintf('%g bar', P_cases(i)))
    legend(h, {'NH_3', 'N_2', 'H_2'}, 'Location', 'northeast')
    xlim([0 L])
    ylim([0 1])
    grid on

    fprintf('%7.0f %9.4f %8.4f %8.4f %10.1f\n', ...
        P_cases(i), moleFrac(end,:), 100*X);
end

%% Effect of feed and wall temperature on outlet conversion (Figure 8,9)

% Figure 8: wall fixed at 450 °C, feed 400-500 °C
% Figure 9: feed fixed at 450 °C, wall 450-550 °C

T_feed_list = 400:5:500;         % [°C]
T_wall_list = 450:5:550;         % [°C]

X_feed  = zeros(size(T_feed_list));
X_wall  = zeros(size(T_wall_list));
Tout_wall = zeros(size(T_wall_list));

% Feed temperature changes, wall stays at 450 °C
for i = 1:length(T_feed_list)
    [z, y] = ode15s(@(z,y) pfr(z, y, Ptot, Tw, U), zspan, [nNH3_0; 0; 0; T_feed_list(i)+273.15], opts);
    X_feed(i) = 1 - y(end,1)/nNH3_0;
end

fprintf('\nWall 450 °C, feed 500 °C: X out = %.1f %%\n', 100*X_feed(end))

% Wall temperature changes, feed stays at 450 °C

for i = 1:length(T_wall_list)
    Tw_i = T_wall_list(i) + 273.15;
    [z, y] = ode15s(@(z,y) pfr(z, y, Ptot, Tw_i, U), zspan, y0, opts);
    X_wall(i)    = 1 - y(end,1)/nNH3_0;
    Tout_wall(i) = y(end,4) - 273.15;
end

fprintf('\nFeed fixed at 450 °C, 1 bar\n')
fprintf('%12s %14s %12s\n', 'Wall [°C]', 'Out T [°C]', 'X out [%]')
fprintf('%12.0f %14.1f %12.1f\n', [T_wall_list; Tout_wall; 100*X_wall])

figure('Name', 'Figures 8-9: Effect of feed and wall temperature', 'NumberTitle', 'off')
subplot(1,2,1)
plot(T_feed_list, 100*X_feed, 'LineWidth', 1.5)
xlabel('Feed temperature [°C]')
ylabel('Outlet NH_3 conversion [%]')
title('Fixed wall: 450 °C')
ylim([75 101])
grid on

subplot(1,2,2)
plot(T_wall_list, 100*X_wall, 'LineWidth', 1.5)
xlabel('Wall temperature [°C]')
ylabel('Outlet NH_3 conversion [%]')
title('Fixed feed: 450 °C')
ylim([75 101])
grid on

%% Effect of the wall-to-gas heat-transfer coefficient (Figure 10)

% Feed and wall at 450 °C, 1 bar

U_list = [225 350 450 600 900];  % [W/(m2 K)]
X_U = zeros(size(U_list));

for i = 1:length(U_list)
    [z, y] = ode15s(@(z,y) pfr(z, y, Ptot, Tw, U_list(i)), zspan, y0, opts);
    X_U(i) = 1 - y(end,1)/nNH3_0;
end

fprintf('\nFeed and wall at 450 °C, 1 bar\n')
fprintf('%14s %12s\n', 'U [W/(m2 K)]', 'X out [%]')
fprintf('%14.0f %12.1f\n', [U_list; 100*X_U])

figure('Name', 'Figure 10: Effect of the heat-transfer coefficient U', 'NumberTitle', 'off')
plot(U_list, 100*X_U, 'o-', 'LineWidth', 1.5)
xlabel('Wall-to-gas U [W/(m^2 K)]')
ylabel('Outlet NH_3 conversion [%]')
ylim([50 101])
grid on

%% Effect of pressure on outlet conversion (Figure 11)

% Feed and wall at 450 °C

P_list = [1 5 10 20 40];         % [bar]
X_P_out = zeros(size(P_list));

for i = 1:length(P_list)
    [z, y] = ode15s(@(z,y) pfr(z, y, P_list(i), Tw, U), zspan, y0, opts);
    X_P_out(i) = 1 - y(end,1)/nNH3_0;
end

figure('Name', 'Figure 11: Effect of pressure on outlet conversion', 'NumberTitle', 'off')
plot(P_list, 100*X_P_out, 'o-', 'LineWidth', 1.5)
xlabel('Total pressure [bar]')
ylabel('Outlet NH_3 conversion [%]')
ylim([0 100])
grid on

%% Pressure drop along the tube, Ergun equation (Figure 12)

% Feed and wall at 450 °C. P is a 5th state: y = [n_NH3; n_N2; n_H2; T; P]
% At 1 bar the pressure falls to ~0 after about 0.7 m (see the if in pbr)

d_p = 2*7.2e-3;   % spherical pellet diameter [m], Realpe et al. (2024), Table 4 (spheres)
                  % (equivalent diameter 6*Vp/Sp = d for a sphere)
P_in = [1 5 10 20 30 40];        % inlet pressures [bar]
zspan_dP = linspace(0, L, 1001); % finer grid, to locate where P reaches ~0 at 1 bar [m]

% Size of the viscous term compared with the inertial term.
% D = 0.1016 m, mu = 2.57e-5 Pa s, eps_b = 0.40 (same values as in pfr and pbr)

G     = mdotNH3_0/3600/(pi*0.1016^2/4);   % [kg/(m2 s)]
Re_p  = G*d_p/2.57e-5;                     % particle Reynolds number, mu = 2.57e-5 Pa s [-]
ratio = 1.75*Re_p/(150*(1 - 0.40));        % inertial term / viscous term [-]
fprintf('\nErgun: G = %.2f kg/(m2 s), Re_p = %.0f, inertial/viscous term = %.0f\n', G, Re_p, ratio)

P_out = zeros(size(P_in));       % outlet pressure [bar]
X_dP  = zeros(size(P_in));       % outlet conversion with pressure drop [-]
X_cP  = zeros(size(P_in));       % outlet conversion at constant pressure [-]

figure('Name', 'Figure 12: Pressure along the tube (Ergun)', 'NumberTitle', 'off')
hold on
for i = 1:length(P_in)
    [z, y]    = ode15s(@(z,y) pbr(z, y, Tw, U, d_p), zspan_dP, [nNH3_0; 0; 0; T0; P_in(i)], opts);
    [~, y_cP] = ode15s(@(z,y) pfr(z, y, P_in(i), Tw, U), zspan, y0, opts);

    P_out(i) = y(end,5);
    X_dP(i)  = 1 - y(end,1)/nNH3_0;
    X_cP(i)  = 1 - y_cP(end,1)/nNH3_0;
    if P_in(i) == 1
        z_zero = z(find(y(:,5) < 0.02, 1));   % position where the pressure has fallen to ~0 [m]
    end

    plot(z, y(:,5), 'LineWidth', 1.5)   % pressure along the tube [bar]
end
hold off
xlabel('Axial position [m]')
ylabel('Pressure [bar]')
xlim([0 L])
ylim([0 42])
grid on
legend(string(P_in) + " bar", 'Location', 'eastoutside')

fprintf('\nPressure drop (Ergun), feed and wall at 450 °C, d_p = %.1f mm\n', 1000*d_p)
fprintf('%10s %12s %10s %15s %15s\n', 'P in [bar]', 'P out [bar]', 'dP [bar]', 'X with dP [%]', 'X const P [%]')
fprintf('%10.0f %12.3f %10.3f %15.1f %15.1f\n', [P_in; P_out; P_in - P_out; 100*X_dP; 100*X_cP])
fprintf('1 bar inlet: pressure falls to ~0 at z = %.2f m\n', z_zero)

%% Effect of H2 removal  (Figure 13)

% A fraction f of the H2 formed is removed as soon as it forms:
%   dn_H2/dz = 3*r_z*(1-f); the other balances are unchanged.

f_list = 0:0.1:0.9;                       % fraction of formed H2 removed
Pm     = [1 20 40];                       % [bar]
X_m    = zeros(length(Pm), length(f_list));
for i = 1:length(Pm)
    for j = 1:length(f_list)
        f= f_list(j);
        odefun = @(z,y) [1; 1; 1-f; 1].*pfr(z, y, Pm(i), Tw, U);
        [z, y] = ode15s(odefun, zspan, y0, opts);
        X_m(i,j) = 1 - y(end,1)/nNH3_0;
    end
end

fprintf('\nH2 removal: outlet conversion [%%] at f = 0 and f = 0.9\n')
fprintf('%8s %10s %10s\n', 'P [bar]', 'X, f=0', 'X, f=0.9')
fprintf('%8.0f %10.2f %10.2f\n', [Pm; 100*X_m(:,1)'; 100*X_m(:,end)'])

figure('Name', 'Figure 13: Effect of H2 removal', 'NumberTitle', 'off')
plot(f_list, 100*X_m', 'o-', 'LineWidth', 1.5)
xlabel('Fraction of formed H_2 removed, f [-]')
ylabel('NH_3 conversion [%]')
legend('1 bar', '20 bar', '40 bar', 'Location', 'eastoutside')
ylim([30 101])
grid on

%% Local functions

function dydz = pfr(~, y, P, Tw, U)
% Mole and energy balances for one tube.
% y = [n_NH3; n_N2; n_H2; T]
% flows [mol/s]
% T [K]
% P total pressure [bar]
% Tw wall temperature [K]
% U [W/(m2 K)]

% Kinetics, Co-Ba/CeO2 (Realpe et al.)
k0 = 3.33e10;                       % [mol/(g h)]
Ea = 154.1e3;                       % [J/mol]
R  = 8.314;                         % [J/(mol K)]
alpha_a = 0.07;  beta_a = 0.05;     % [1/bar]
alpha_b = -0.31; beta_b = 0.19;     % [1/bar]
gamma_b = -0.29;                    % [-]

% Tube and catalyst
D = 0.1016;                         % tube diameter [m]
rho_pellet = 1300;                  % pellet density [kg/m3]
eps_b = 0.40;                       % bed void fraction [-]
Wcat_per_m = 1000*rho_pellet*(1-eps_b)*pi*D^2/4;   % Wcat/L [g/m]

n = y(1:3);     % molar flows [n_NH3; n_N2; n_H2] [mol/s]
T = y(4);

% Partial pressures [bar] (p0 = 1 bar)
p = n/sum(n)*P;
pNH3 = p(1);  pN2 = p(2);  pH2 = p(3);

% Rate of NH3 disappearance [mol/(g h)]
[Kp, dH] = ammonia_Kp(T);           % dH [kJ/mol reaction]
Qp = pN2*pH2^3/pNH3^2;
a = alpha_a*P/(1 + beta_a*P);       % order of reaction in respect to NH3
b = alpha_b*P/(1 + beta_b*P) + gamma_b; % order of reaction in respect to H2
r = k0*exp(-Ea/(R*T)) * pNH3^a * max(pH2,1e-4)^b * (1 - Qp/Kp);

% Reaction rate per metre of tube [mol/(m s)]
rz = Wcat_per_m*r/(2*3600);

% Mole balances
dF = [-2; 1; 3]*rz;

% Energy balance
Cp = ammonia_cp(T);          % [J/(mol K)]
dT = (U*pi*D*(Tw - T) - 1000*dH*rz)/sum(n.*Cp);

dydz = [dF; dT];
end

function dydz = pbr(z, y, Tw, U, d_p)
% pfr balances + Ergun pressure drop for one tube.
% y = [n_NH3; n_N2; n_H2; T; P], flows [mol/s], T [K], P [bar]
% d_p pellet diameter [m]

% Stop all changes once the pressure has fallen to 0 
if y(5) < 0.01
    dydz = zeros(5,1);
    return
end

D     = 0.1016;                          % tube diameter [m]
eps_b = 0.40;                            % bed void fraction [-]
Ac    = pi*D^2/4;                        % tube cross-section [m2]
M     = [17.031; 28.014; 2.016]*1e-3;    % molar masses NH3, N2, H2 [kg/mol]
mu    = 2.57e-5;                         % gas viscosity, NH3 at 450 °C and 1 bar (NIST), kept constant [Pa s]
R     = 8.314;                           % gas constant [J/(mol K)]

n = y(1:3);                              % molar flows [mol/s]
T = y(4);                                % temperature [K]
P = y(5)*1e5;                            % local pressure [Pa]

% Mole and energy balances at the local pressure
dndz = pfr(z, y(1:4), y(5), Tw, U);

% Gas velocity and density (ideal gas)
u_s   = sum(n)*R*T/(P*Ac);               % superficial velocity [m/s]
M_mix = sum(n.*M)/sum(n);                % mean molar mass [kg/mol]
rho_g = P*M_mix/(R*T);                   % gas density [kg/m3]

% Ergun equation [Pa/m]
dPdz = -( 150*mu*(1-eps_b)^2/(d_p^2*eps_b^3)*u_s + 1.75*rho_g*(1-eps_b)/(d_p*eps_b^3)*u_s^2 );

dydz = [dndz; dPdz/1e5];                 % dP/dz in [bar/m]

end
