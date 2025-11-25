
clear; close all; clc;

%% Pack / cell parameters (from PPT + typical assumptions)
Ns = 125;        % cells in series
Np = 2;          % cells in parallel
Ncells = Ns * Np;

Ccell_Ah = 50;   % cell capacity (Ah)
Q_pack_Ah = Ccell_Ah * Np;    % pack capacity (Ah) = 100 Ah
V_cell_nom = 3.2;            % nominal cell voltage (V) (ppt)
V_pack_nom = Ns * V_cell_nom;% ~400 V

R_cell = 0.005;  % cell internal resistance (Ohm) - adjust as needed

% Thermal params
cell_mass = 0.94;         % kg per cell (approx)
m_pack = Ncells * cell_mass;
c_p = 900;                % J/(kg*K)
C_th = m_pack * c_p;      % thermal capacity (J/K)
hA = 10;                  % W/K effective convection (air cooled) - adjust
T_amb = 298.15;           % ambient temperature (K) = 25 C

OCV_at_0 = 3.05; OCV_at_1 = 3.35; % V per cell (choose conservative values)
ocv = @(soc) OCV_at_0 + (OCV_at_1-OCV_at_0).*soc; % linear approx

%% Simulation setup
t_end = 1800;       % simulation time in seconds (30 minutes)
dt = 1;             % time step (s)
t = 0:dt:t_end;

Pload = zeros(size(t));
% baseline cruising consumption small
Pload(:) = 2000; % baseline ~2 kW (electronics + rolling)
rng(1);
for k=1:20
    idx = randi([10 length(t)-20]);
    dur = randi([4,12]); % burst duration seconds
    amp = randi([10000,60000]); % 10kW to 60kW peaks (motor)
    Pload(idx:min(idx+dur,length(t))) = Pload(idx:min(idx+dur,length(t))) + amp;
end
% ensure not exceeding pack capability: motor peak 80kW => pack must supply up to ~200 A
Pload = min(Pload, 80000);

%% initial conditions
SOC0 = 0.95;   % 95% initial SOC
SOC = zeros(size(t));
SOC(1) = SOC0;
Tpack = zeros(size(t));
Tpack(1) = T_amb;  % initial temp = ambient

Vpack = zeros(size(t));

%% simulation loop
for k = 1:length(t)-1
    P = Pload(k); % demanded pack power (W). Positive = discharge
    % Compute instantaneous pack current using pack voltage approximation:
    % Use last SOC for OCV estimate
    Vcell = ocv(SOC(k));
    V_pack_est = Ns * Vcell;
    % add small drop due to internal resistance for initial current estimate
    Ipack = 0;
    if V_pack_est > 0
        Ipack = P / V_pack_est;  % sign: positive -> discharge current
    end
    % saturate current to pack capability
    Ipack_max = Np * 250; % from PPT: cell max 250 A each => pack theoretical max 500 A
    Ipack = max(min(Ipack, Ipack_max), -Ipack_max);

    % Current per cell (each parallel cell shares current ideally)
    I_cell = Ipack / Np;

    % Voltage drop across internal resistance (string-level)
    V_drop = Ns * (R_cell * I_cell); % sum of series cell drops
    Vpack(k) = V_pack_est - V_drop;

    % Update SOC: Ah drained during dt
    Ah_drained = (Ipack * dt) / 3600; % A * s -> Ah
    SOC(k+1) = SOC(k) - Ah_drained / Q_pack_Ah;
    SOC(k+1) = max(min(SOC(k+1),1),0);

    % Heat generation (J/s = W)
    % heat per cell = I_cell^2 * R_cell; total pack heat = Ncells * heat_cell
    q_cell = (I_cell^2) * R_cell;
    q_pack = Ncells * q_cell; % W

    % Thermal dynamics (simple Euler)
    dTdt = (q_pack - hA*(Tpack(k) - T_amb)) / C_th;
    Tpack(k+1) = Tpack(k) + dTdt * dt;
end
% fill last voltage
Vpack(end) = Ns * ocv(SOC(end)) - Ns * R_cell * ( (Pload(end) / (Ns * ocv(SOC(end))) ) / Np );

%% Plot results
figure('Color','w','Position',[100 100 900 600]);
subplot(3,1,1);
plot(t/60, Pload/1000,'LineWidth',1.2); xlabel('Time (min)'); ylabel('Pack Power (kW)');
title('Pack power demand (stop-and-go profile)'); grid on;

subplot(3,1,2);
plot(t/60, SOC*100,'LineWidth',1.2); xlabel('Time (min)'); ylabel('SOC (%)');
title('State of Charge'); grid on;

subplot(3,1,3);
plot(t/60, Tpack-273.15,'LineWidth',1.2); xlabel('Time (min)'); ylabel('Pack Temp (°C)');
title('Pack temperature (lumped)'); grid on;

% show pack voltage and current summary
figure('Color','w','Position',[200 200 700 350]);
yyaxis left
plot(t/60, Vpack,'LineWidth',1.2); ylabel('Pack Voltage (V)');
yyaxis right
Ipack_time = Pload ./ max(Vpack,1e-3);
plot(t/60, Ipack_time,'LineWidth',1.0); ylabel('Pack Current (A)');
xlabel('Time (min)'); title('Pack voltage and current'); grid on;

% quick stats
fprintf('Init SOC: %.1f%%, Final SOC: %.1f%%\n', SOC0*100, SOC(end)*100);
E_used_kWh = trapz(t, Pload)/3600/1000;
fprintf('Energy used in sim: %.3f kWh\n', E_used_kWh);

