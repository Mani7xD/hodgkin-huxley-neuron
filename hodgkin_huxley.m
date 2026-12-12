% hodgkin_huxley.m
% Hodgkin-Huxley single-neuron simulation (squid giant axon, modern -65 mV convention).
% Corrected version of the original script. Changes are marked "FIX".
% Needs MATLAB R2016b or newer (local functions at the end of a script).

clear; close all; clc;

%% Simulation parameters
dt    = 0.01;                    % time step (ms)
t_end = 50;                      % duration (ms)
num_steps = round(t_end / dt) + 1;   % FIX: round() guarantees an integer; +1 includes t = 0
t_values  = (0:num_steps-1) * dt;    % FIX: exact spacing dt (linspace gave 0.010002)

%% Input current (uA/cm^2). Positive = depolarising (inward stimulus).
input_type = 'step';             % 'sine' | 'constant' | 'step' | 'pulses'
switch input_type
    case 'sine'
        I_in = 10 * sin(2*pi*0.2*t_values);          % 0.2 cycles/ms = 200 Hz
    case 'constant'
        I_in = 10 * ones(size(t_values));
    case 'step'
        I_in = 10 * (t_values > 5 & t_values < 15);
    case 'pulses'
        I_in = 20 * (mod(t_values, 10) < 1);          % 1 ms pulse every 10 ms
end

%% Constants
C    = 1;      % membrane capacitance (uF/cm^2)
g_Na = 120;    % max sodium conductance (mS/cm^2)
g_K  = 36;     % max potassium conductance (mS/cm^2)
g_L  = 0.3;    % leak conductance (mS/cm^2)
E_Na = 50;     % sodium reversal potential (mV)
E_K  = -77;    % potassium reversal potential (mV)
E_L  = -54.4;  % leak reversal potential (mV)

%% Initial conditions: gates at their steady state for V = -65 mV
V = -65;
[am, bm, ah, bh, an, bn] = hh_rates(V);
m = am / (am + bm);              % FIX: exact resting values (0.0529, 0.5961, 0.3177)
h = ah / (ah + bh);
n = an / (an + bn);

%% Storage (index 1 holds the initial state at t = 0)
V_values = zeros(1, num_steps);  V_values(1) = V;   % FIX: store the state before stepping
m_values = zeros(1, num_steps);  m_values(1) = m;
h_values = zeros(1, num_steps);  h_values(1) = h;
n_values = zeros(1, num_steps);  n_values(1) = n;

%% Simulation loop (forward Euler)
for i = 1:num_steps-1
    [am, bm, ah, bh, an, bn] = hh_rates(V);

    % Ionic currents (positive = outward)
    I_Na = g_Na * m^3 * h * (V - E_Na);
    I_K  = g_K  * n^4     * (V - E_K);
    I_L  = g_L            * (V - E_L);

    % FIX: C dV/dt = I_in - I_ion. The original subtracted I_in too,
    % so a positive stimulus hyperpolarised the cell.
    dV = (I_in(i) - (I_Na + I_K + I_L)) / C;

    % Update all states from the same time point
    V = V + dt * dV;
    m = m + dt * (am * (1 - m) - bm * m);
    h = h + dt * (ah * (1 - h) - bh * h);
    n = n + dt * (an * (1 - n) - bn * n);

    V_values(i+1) = V;
    m_values(i+1) = m;
    h_values(i+1) = h;
    n_values(i+1) = n;
end

%% Report
spike_idx = find(V_values(1:end-1) < 0 & V_values(2:end) >= 0) + 1;
fprintf('Input: %s, %d spike(s)\n', input_type, numel(spike_idx));
fprintf('Spike times (ms): %s\n', mat2str(round(t_values(spike_idx), 2)));

%% Plot
figure('Name', 'Hodgkin-Huxley');
subplot(3,1,1);
plot(t_values, V_values, 'k');
title('Membrane potential'); ylabel('V (mV)'); grid on;

subplot(3,1,2);
plot(t_values, m_values, t_values, h_values, t_values, n_values);
title('Gating variables'); ylabel('value'); legend('m', 'h', 'n'); grid on;

subplot(3,1,3);
plot(t_values, I_in, 'r');
title('Injected current'); xlabel('Time (ms)'); ylabel('I (\muA/cm^2)'); grid on;

%% Local functions
function [am, bm, ah, bh, an, bn] = hh_rates(V)
    % Rate constants (1/ms). alpha_m and alpha_n are 0/0 at V = -40 and -55;
    % FIX: use their limits there instead of returning NaN.
    if abs(V + 40) < 1e-7, am = 1.0; else, am = 0.1 * (V + 40) / (1 - exp(-(V + 40) / 10)); end
    bm = 4 * exp(-(V + 65) / 18);
    ah = 0.07 * exp(-(V + 65) / 20);
    bh = 1 / (1 + exp(-(V + 35) / 10));
    if abs(V + 55) < 1e-7, an = 0.1; else, an = 0.01 * (V + 55) / (1 - exp(-(V + 55) / 10)); end
    bn = 0.125 * exp(-(V + 65) / 80);
end
