%% Compressed-Air Tank Discharge Model (Isothermal Ideal Gas)
% This script simulates the pressure and mass evolution of a compressed-air
% storage tank using the dynamic model derived in the report.

clear; clc; close all;

%% -----------------------------
%  Model Parameters
%  -----------------------------
V       = 0.010;          % Tank volume [m^3]
T       = 293;            % Temperature [K]
R       = 287;            % Gas constant for air [J/(kg*K)]
P_atm   = 101325;         % Atmospheric pressure [Pa]

C_d     = 0.70;           % Discharge coefficient
A       = 2e-6;           % Valve/orifice area [m^2]  (example)

P_high  = 5e5;            % Initial tank pressure [Pa]
m0      = (P_high * V) / (R*T);   % Initial mass from ideal gas law

%% Time span for simulation
t_end = 50;               % seconds
tspan = [0 t_end];

%% Pack parameters into structure
params.V     = V;
params.T     = T;
params.R     = R;
params.P_atm = P_atm;
params.C_d   = C_d;
params.A     = A;

%% -----------------------------
%  Run the simulation
%  -----------------------------
[t, m] = ode45(@(t,m) tankODE(t,m,params), tspan, m0);
   

%% Compute pressure output
P = (m .* R .* T) ./ V;

%% -----------------------------
%  Plot results
%  -----------------------------
figure;
subplot(2,1,1);
plot(t, P/1e5, 'LineWidth',1.6);
xlabel('Time [s]');
ylabel('Pressure [bar]');
grid on;
title('Tank Pressure During Discharge');

subplot(2,1,2);
plot(t, m, 'LineWidth',1.6);
xlabel('Time [s]');
ylabel('Mass [kg]');
grid on;
title('Mass of Air in Tank');

function dm_dt = tankODE(~, m, p)
% tankODE : Computes dm/dt for the compressed-air tank.
%
% Inputs:
%   m  - current mass [kg]
%   p  - parameter structure with fields:
%        V, R, T, P_atm, C_d, A
%
% Output:
%   dm_dt - time derivative of mass [kg/s]

% Unpack parameters
V     = p.V;
R     = p.R;
T     = p.T;
P_atm = p.P_atm;
C_d   = p.C_d;
A     = p.A;

% Compute pressure
P = (m * R * T) / V;

% Prevent negative pressure and numerical issues
if P <= P_atm
    dm_dt = 0;
    return;
end

% Gas density inside tank
rho = m / V;

% Outflow mass rate (orifice equation)
m_dot_out = C_d * A * sqrt( 2 * rho * (P - P_atm) );

% Mass balance
dm_dt = -m_dot_out;

end


