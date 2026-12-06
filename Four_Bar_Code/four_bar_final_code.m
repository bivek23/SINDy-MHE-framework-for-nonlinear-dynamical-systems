close all; 
clc; clear;


addpath('C:\Users\bivek\CasADi')
import casadi.*


% Four-bar Mechanism parameters


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% PARAMETERS %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% Physical Parameters
% Physical constants
g = 9.81; param.g = g;


% Lengths
L1 = 10; param.L1 = L1;
L2 = 2; param.L2 = L2;
L3 = 8; param.L3 = L3;
L4 = 5; param.L4 = L4;
LO1F = 1; param.LO1F = LO1F;
LO1E = 1; param.LO1E = LO1E;


% Masses
m2 = 2; param.m2 = m2;
m3 = 8; param.m3 = m3;
m4 = 5; param.m4 = m4;


% Parameter array
param.mech = [g L2 L3 L4 L1 LO1F LO1E m2 m3 m4];


%% HYdraulic Parameters


% Pressures
pP = 7.6e6; param.pP = pP;
pT = 0.1e6; param.pT = pT;


% Valve parameters
Cvd = 2.138e-8; param.Cvd = Cvd;


% Volumes
Vh1 = 4.71e-5; param.Vh1 = Vh1;
Vh2 = 3.14e-5; param.Vh2 = Vh2;
Vh3 = 7.85e-5; param.Vh3 = Vh3;


% Flow parameters
At = 2.83e-5; param.At = At;
Cd = 0.8; param.Cd = Cd;


% Fluid properties
rho_oil = 850; param.rho_oil = rho_oil;
Bh = 550e6; param.Bh = Bh;
Boil = 1500e6; param.Boil = Boil;
Bc = 31500e6; param.Bc = Bc;


% Cylinder parameters
l_cyl = 0.9; param.l_cyl = l_cyl;
c1 = 0.432050807568877; param.c1 = c1;
c2 = 1; param.c2 = c2;


% Areas
d2 = 80e-3;
d3 = 35e-3;
As2 = pi * d2^2 / 4; param.As2 = As2;
As3 = pi/4 * (d2^2 - d3^2); param.As3 = As3;


% Forces and friction
Fc = 210; param.Fc = Fc;
vs = 1.25e-2; param.vs = vs;
Fs = 830; param.Fs = Fs;
sigma2 = 330; param.sigma2 = sigma2;
eta = 0.88; param.eta = eta;
tau = 0.0045; param.tau = tau;
p_lim = 2e5; param.p_lim = p_lim;
Cvt = Cd * At * sqrt(2 / rho_oil); param.Cvt =Cvt;


% Parameter array
param.hyd = [pP pT Cvd Vh1 Vh2 Vh3 At Cd rho_oil Bh Boil Bc l_cyl c1 c2 As2 As3 eta Fc vs Fs sigma2 Cvt];




%Data Generation


num_runs = 20;
base_phi2_deg = 60;
variation = 0.20; 


rng(123);


% Generate random factors
rand_factors = 1 + (2 * variation) * (rand(num_runs, 1) - 0.5); 
phi2_variations_deg = base_phi2_deg * rand_factors;




all_x = cell(num_runs, 1);
all_dx = cell(num_runs, 1);
all_u = cell(num_runs, 1);


fprintf('\nStarting data generation for %d random runs...\n', num_runs);


for run_counter = 1:num_runs
    %% Initial Conditions 
    
    phi2_0_deg = phi2_variations_deg(run_counter);
    phi2_0_rad = deg2rad(phi2_0_deg);


    q0 = zeros(10,1); q0_dot = zeros(10,1); U0 = 0;
    
    q0(6:10) = [phi2_0_rad; deg2rad(200);  deg2rad(310); 1.5; deg2rad(30)];
    
    % Solve for initial conditions (keeping q0(6) fixed)
    options = optimoptions('fsolve', 'Display', 'off', 'TolFun', 1e-9, 'TolX', 1e-9);
    X0_init = [q0(1:5); q0(7:10)];  % Variables to solve for
    X0 = fsolve(@(X) Ch([X(1:5); q0(6); X(6:9)]', param.mech), X0_init, options);
    
    %Extract Initial Conditions of states
    q0([1:5, 7:10]) = X0;
    
    p3 = 3.5e6; p_lim = 0.2e6;


    p0 = peq_sym(q0',param.mech,p3,param.hyd);
    
    %Simulation
    dt = 0.001;
    t_span = 0:dt:6;
    options = odeset('MaxStep', dt, 'RelTol', 1e-6, 'AbsTol', 1e-8);
    
    Z0 = [q0; q0_dot; p0; U0];
    
    odefun = @(t,X)f(t,X,param);




    fprintf('Run %d/%d: phi2(0)=%.4f deg, Simulating...\n', run_counter, num_runs, phi2_0_deg);
    tic
    [t,vsol] = ode15s(odefun,t_span,Z0,options);
    toc
    
    % %Extraction of results
    % %States
    % xG2 = vsol(:,1); yG2 = vsol(:,2); zG2 = vsol(:,3); 
    % psi2 = vsol(:,4); theta2 = vsol(:,5); phi2 = vsol(:,6);
    % phi32 = vsol(:,7); phi43 = vsol(:,8); s = vsol(:,9); alpha = vsol(:,10);
    % 
    % 
    % % Velocities
    % xG2_dot = vsol(:,11); 
    % yG2_dot = vsol(:,12); 
    % zG2_dot = vsol(:,13);
    % psi2_dot = vsol(:,14); 
    % theta2_dot = vsol(:,15); 
    % phi2_dot = vsol(:,16);
    % phi32_dot = vsol(:,17); 
    % phi43_dot = vsol(:,18); 
    % s_dot = vsol(:,19); 
    % alpha_dot = vsol(:,20);
    % 
    % % Pressures
    % p1 = vsol(:,21); p2 = vsol(:,22); p3 = vsol(:,23);
    % dp12 = abs(p1-p2);
    % 
    % U = vsol(:,24);




    %Velocities
    for k = 1:length(t)
        X_dot_analytical(k,:) = f(t(k), vsol(k,:)', param);
    end


    
% --- D. Store Data ---
    
    data_struct.t = t;
    data_struct.vsol = vsol;
    data_struct.X_dot_analytical = X_dot_analytical;
    data_struct.phi2_initial_deg = phi2_0_deg;
    
    simulation_data{run_counter} = data_struct;


end


fprintf('--- Data Generation Complete. %d datasets stored. ---\n', num_runs);








%% Helper Functions
function dxdt = f(t,X,Param)


%X = [q0,q0_dot,p0,U0]


    q = X(1:10,1)';
    q_dot = X(11:20,1)';
    p = X(21:23,1)';
    p1 = p(1,1); p2 = p(1,2); p3 = p(1,3);
    U = X(24,1);
    


    % Hydraulic Parameters
    pP = Param.pP; pT = Param.pT; rho_oil = Param.rho_oil;
    Boil = Param.Boil; Bh = Param.Bh; Bc = Param.Bc;
    Vh1 = Param.Vh1; Vh2 = Param.Vh2; Vh3 = Param.Vh3;
    Cvd = Param.Cvd; Cd = Param.Cd;
    
    l_cyl = Param.l_cyl; c1 = Param.c1; c2 = Param.c2;
    Fc = Param.Fc; Fs = Param.Fs; vs = Param.vs;
    sigma2 = Param.sigma2; tau = Param.tau;
    p_lim = Param.p_lim;
    As2 = Param.As2; As3 = Param.As3;
    At = Param.At;


    Cvt = Cd * At * sqrt(2 / rho_oil);


    % valve command
    if (t < 1) || (t > 2.5 && t < 3.5) || (t > 5 && t < 6)
        Uref = 0;
    elseif (t >= 1 && t <= 2.5)
        Uref = 10;
    elseif (t >= 3.5 && t <= 5)
        Uref = -10;
    else
        Uref = 0;
    end


    % cylinder geometry
    l2 = q(9) - c1 - c2;
    l2 = max(0, min(l_cyl, l2));
    l3 = l_cyl - l2;
    V1 = Vh1;
    V2 = Vh2 + As2*l2;
    V3 = Vh3 + As3*l3;


    % effective bulk moduli
    Be1 = 1 / (1/Boil + Vh1/(V1*Bh));
    Be2 = 1 / (1/Boil + Vh2/(V2*Bh) + As2*l2/(V2*Bc));
    Be3 = 1 / (1/Boil + Vh3/(V3*Bh) + As3*l3/(V3*Bc));




    % Hydraulic Equations
    % --- Case U > 0 (extension)
    if U > 0
        QA1 = valveFlow(Cvd*U, pP, p1, p_lim);
        QA2 = valveFlow(Cvt,  p1, p2, p_lim);
        QB1 = valveFlow(Cvd*U, p3, pT, p_lim);


    % --- Case U = 0
    elseif abs(U) < 1e-5
        QA1 = 0;
        QB1 = 0;
        QA2 = valveFlow(Cvt, p1, p2, p_lim);


    % --- Case U < 0 (retraction)
    else
        QA1 = valveFlow(Cvd*U, p1, pT, p_lim);
        QA2 = valveFlow(Cvt,  p1, p2, p_lim);
        QB1 = valveFlow(Cvd*U, pP, p3, p_lim);
    end


    % Derivatives
    p1_dot = Be1/V1 * (QA1 - QA2);
    p2_dot = Be2/V2 * (QA2 - As2*q_dot(9));
    p3_dot = Be3/V3 * (As3*q_dot(9) - QB1);


    p_dot = [p1_dot;p2_dot;p3_dot];
    
    % Constants of Baumgarte Stabilization
    alfa = 500; beta = 500;
    
    
    % Generalized force due to Mcrank
    % t1 = 1; t2 = 1.5; M1 = 1*250; % 
    Mcr = 0;
    
    % if t < 0
    % Mcr = 0;
    % elseif t < t1
    %     Mcr = M1 * t;
    % elseif t <= t2
    %     Mcr = M1;
    % else
    %     Mcr = 0;
    % end
    
    % Independent term in the DAE system
    % 
    b = [Q(q,q_dot,p,Param.mech,Param.hyd)+QM2(q,q_dot,Mcr,Param.mech);
        -dxxp(q,q_dot,Param.mech)-2*alfa*Cvel(q,q_dot,Param.mech)-beta*beta*Ch(q,Param.mech)];
    
    
    % Obtaining accelerations and Lagrange multipliers: [q_ddot ; lambdas]
    
    sol = Amat(q,Param.mech)\b;
    a = sol(1:10);


    U_dot = (Uref-U)/tau;
    
    dxdt = [q_dot';a;p_dot;U_dot];


end




function Q = valveFlow(Cv, pA, pB, p_limit)
    dp = pA - pB;
    if abs(dp) < p_limit
        Q = Cv * sqrt(p_limit) * dp / p_limit; % laminar
    else
        Q = Cv * sqrt(abs(dp)) * sign(dp); % turbulent
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% CONCATENATE DATA FOR SINDY TRAINING %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% Initialize large arrays
X_sub = [];       % All pressure states
X_dot_sub = [];   % All pressure derivatives
s_input = [];     % All s values
s_dot_input = []; % All s_dot values
U_input = [];     % All U values


% Loop through the stored data and append
for i = 1:num_runs
    curr_data = simulation_data{i};
    
    % States
    X_sub = [X_sub; curr_data.vsol(:, [21:23,9])];
    
    % Derivatives
    X_dot_sub = [X_dot_sub; curr_data.X_dot_analytical(:, [21:23, 9])];
    
    % Inputs
    s_input     = [s_input; curr_data.vsol(:, 9)];
    s_dot_input = [s_dot_input; curr_data.vsol(:, 19)];
    U_input     = [U_input; curr_data.vsol(:, 24)];
end


fprintf('\nData concatenated. Total training samples: %d\n', size(X_sub, 1));






fprintf('\nStarting Sequential Partitioning (First 80%% Train)...\n');


total_samples = size(X_sub, 1);
train_ratio = 0.90; 




% cv = cvpartition(total_samples,'HoldOut',1-train_ratio);
% 
% train_indices = training(cv);
% val_indices   = test(cv);


% Calculate the index where the split should occur
split_idx = floor(total_samples * train_ratio);


% Create logical arrays for the sequential split
% The first split_idx elements are TRUE (train)
train_indices = false(total_samples, 1);
train_indices(1:split_idx) = true;


% The remaining elements are TRUE (validation/test)
val_indices = false(total_samples, 1);
val_indices(split_idx + 1:end) = true;




fprintf('Training samples: %d (%.1f%%)\n', sum(train_indices), 100 * sum(train_indices) / total_samples);
fprintf('Validation samples: %d (%.1f%%)\n', sum(val_indices), 100 * sum(val_indices) / total_samples);




X_train = X_sub(train_indices,:);
dX_train = X_dot_sub(train_indices,:);
s_train = s_input(train_indices,:);
ds_train = s_dot_input(train_indices,:);
U_train = U_input(train_indices,:);




% --- Hydraulic Library Function for P1, P2, P3 ---


% function Theta_P = poolData_Hydraulic_P_only(X_train, s_data, sd_data, U_data, params)
% 
%     p1 = X_train(:, 1);
%     p2 = X_train(:, 2);
%     p3 = X_train(:, 3);
%     s = s_data;
%     sd = sd_data;
%     U = U_data;
% 
%     % --- 1. Pre-calculate Geometric and Pressure Terms ---
% 
%     % Constants from params struct (using field access for clarity)
%     pP = params.pP; 
%     pT = params.pT; 
%     l_cyl = params.l_cyl;
%     c1 = params.c1; 
%     c2 = params.c2; 
%     As2 = params.As2;
%     As3 = params.As3;
% 
%     % Dependent Volumes (V2, V3 depend on stroke s)
%     l2 = max(0, min(l_cyl, s - c1 - c2));
%     l3 = l_cyl - l2;
%     V1_const = params.Vh1; 
%     V2 = params.Vh2 + As2*l2;
%     V3 = params.Vh3 + As3*l3;
% 
%     % Inverse Volumes (1/V - Geometric Scaling Factor)
%     inv_V1 = 1./V1_const;
%     inv_V2 = 1./V2;
%     inv_V3 = 1./V3;
% 
%     % Pressure Differentials (The 'driving force' for flow)
%     dp_P1 = pP - p1; % P -> 1
%     dp_1T = p1 - pT; % 1 -> T
%     dp_3T = p3 - pT; % 3 -> T
%     dp_P3 = pP - p3; % P -> 3
%     dp_12 = p1 - p2; % 1 -> 2
% 
% 
%     Up  = max(U,0);
%     Un = min(U,0);
% 
% 
%     % --- 2. Flow Rate Terms (Q) ---
%     % Q depends on |U| (command) and |dp| (pressure)
% 
%     % A. Turbulent Flow Terms (Q ~ |U| * sqrt(|dp|) * sign(dp))
%     % U-gating: (U > 0) is extension, (U < 0) is retraction.
%     Q_P1_turb = Up .* sqrt(abs(dp_P1)) .* sign(dp_P1); % P -> 1 (Extension Supply)
%     Q_3T_turb = Up .* sqrt(abs(dp_3T)) .* sign(dp_3T); % 3 -> T (Extension Return)
%     Q_1T_turb = Un .* sqrt(abs(dp_1T)) .* sign(dp_1T); % 1 -> T (Retraction Supply)
%     Q_P3_turb = Un .* sqrt(abs(dp_P3)) .* sign(dp_P3); % P -> 3 (Retraction Return)
%     Q_12_turb = sqrt(abs(dp_12)) .* sign(dp_12);                        % Fixed Orifice 1 -> 2
% 
%     % B. Laminar Flow Terms (Q ~ |U| * dp)
%     Q_P1_lam = Up .* dp_P1;
%     Q_3T_lam = Un .* dp_3T;
%     Q_1T_lam = Up .* dp_1T;
%     Q_P3_lam = Un .* dp_P3;
%     Q_12_lam = dp_12;
% 
% 
%     % --- 3. Assemble Library Terms (Theta_P) ---
% 
%     % Group A: Base States & Inputs (Linear/Low-Order Terms)
%     Theta_P_Base = [ones(size(s)), p1, p2, p3, s, sd, U]; 
% 
%     % Group B: Physics-Informed (Main Flow Terms: (Be/V) * Q)
%     Theta_P_Flow_Volume = [ ...
%         % Extension/Supply Mode
%         Q_P1_turb.*inv_V1, Q_3T_turb.*inv_V3, ...
%         Q_P1_lam.*inv_V1, Q_3T_lam.*inv_V3, ...
%         ...% Retraction Mode
%         Q_1T_turb.*inv_V1, Q_P3_turb.*inv_V3, ... 
%         Q_1T_lam.*inv_V1, Q_P3_lam.*inv_V3, ...
%         ...% Fixed Orifice (p1 <-> p2)
%         Q_12_turb.*inv_V1, Q_12_turb.*inv_V2, ... 
%         Q_12_lam.*inv_V1, Q_12_lam.*inv_V2 ...
%     ];
% 
%     % Group C: Geometric & Piston Motion Terms (1/V and As*s_dot/V)
%     Theta_P_Geometry = [ ...
%         inv_V2, inv_V3, ... % Inverse Volumes (needed for Be/V constant term)
%         sd.*inv_V2, sd.*inv_V3  % Piston Motion Flow (As*s_dot / V)
%     ];
% 
%     % Group D: Higher-Order & Interaction Terms (Error/Leakage/Correction)
%     Theta_P_HighOrder = [ ...
%         p1.*p2, p2.*p3, ... % State Interactions
%         p1.^2, p2.^2, ...   % Non-linear state dependence
%         s.^2, s.^3, ...     % Higher-order geometric effects
%         U.^2, sd.^2 ...        % Higher-order input effects
%         p1.*inv_V2,p2.*inv_V3
%     ];
% 
%     % Final Concatenation
%     Theta_P = [Theta_P_Base, Theta_P_Flow_Volume, Theta_P_Geometry, Theta_P_HighOrder]; 
% 
% end


function Theta_P = poolData_Hydraulic_P_only(X_train, sd_data, U_data, params)


    p1 = X_train(:,1);
    p2 = X_train(:,2);
    p3 = X_train(:,3);
    s  = X_train(:,4);
    sd = sd_data;
    U  = U_data;


    %% --- Parameters ---
    pP = params.pP; 
    pT = params.pT; 
    l_cyl = params.l_cyl;
    c1 = params.c1; 
    c2 = params.c2; 
    As2 = params.As2;
    As3 = params.As3;


    %% --- Volumes ---
    l2 = max(0, min(l_cyl, s - c1 - c2));
    l3 = l_cyl - l2;


    V1 = params.Vh1;
    V2 = params.Vh2 + As2.*l2;
    V3 = params.Vh3 + As3.*l3;


    inv_V1 = 1./V1;
    inv_V2 = 1./V2;
    inv_V3 = 1./V3;


    %% --- Pressure Differences ---
    dp_P1 = pP - p1;
    dp_1T = p1 - pT;
    dp_3T = p3 - pT;
    dp_P3 = pP - p3;
    dp_12 = p1 - p2;


    %% --- Input Gating ---
    Up = max(U,0);
    Un = min(U,0);


    % --- Flow Terms ---
    % Q_P1_turb = Up .* sqrt(abs(dp_P1)) .* sign(dp_P1);
    % Q_3T_turb = Up .* sqrt(abs(dp_3T)) .* sign(dp_3T);
    % Q_1T_turb = Un .* sqrt(abs(dp_1T)) .* sign(dp_1T);
    % Q_P3_turb = Un .* sqrt(abs(dp_P3)) .* sign(dp_P3);
    % Q_12_turb = sqrt(abs(dp_12)) .* sign(dp_12);
    % 
    % Q_P1_lam = Up .* dp_P1;
    % Q_3T_lam = Un .* dp_3T;
    % Q_1T_lam = Up .* dp_1T;
    % Q_P3_lam = Un .* dp_P3;
    % Q_12_lam = dp_12;
    % 
    % %% --- Full Library (unchanged ordering) ---
    % Theta_P = [ ...
    %     ...% Base
    %     p1, p3,...
    %     ...% Flow / Volume
    %     Q_P1_turb.*inv_V1, Q_3T_turb.*inv_V3, ...
    %     Q_P1_lam.*inv_V1,  Q_3T_lam.*inv_V3, ...
    %     Q_1T_turb.*inv_V1, Q_P3_turb.*inv_V3, ...
    %     Q_1T_lam.*inv_V1,  Q_P3_lam.*inv_V3, ...
    %     Q_12_turb.*inv_V1, Q_12_turb.*inv_V2, ...
    %     Q_12_lam.*inv_V1,  Q_12_lam.*inv_V2, ...
    %     ...% Higher order
    %     p1.*p2, p2.*p3, ...
    %     p1.^2, p2.^2, ...
    %     p1.*inv_V2, p2.*inv_V3 ...
    % ];


    Theta_P = [ p2, p3, ...
             Up .* sqrt(abs(dp_P1)+1e-4).*sign(dp_P1).*inv_V1, ...
             Up .* sqrt(abs(dp_3T)+1e-4).*sign(dp_3T).*inv_V3, ...
             Up.*dp_P1.*inv_V1, Up.*dp_3T.*inv_V3, ...
             Un .* sqrt(abs(dp_1T)+1e-4).*sign(dp_1T).*inv_V1, ...
             Un .* sqrt(abs(dp_P3)+1e-4).*sign(dp_P3).*inv_V3, ...
             Un.*dp_1T.*inv_V1, Un.*dp_P3.*inv_V3, ...
             sqrt(abs(dp_12)+1e-4).*sign(dp_12).*inv_V1, ...
             sqrt(abs(dp_12)+1e-4).*sign(dp_12).*inv_V2, ...
             dp_12.*inv_V1, dp_12.*inv_V2, ...
             p1.*p2, p2.*p3, p1.^2, p2.^2, p1.*inv_V2, p2.*inv_V3];


end






% Function Call for library
Theta_P = poolData_Hydraulic_P_only(X_train, ds_train, U_train, param);


 independent_cols = 1:rank(Theta_P);


% [Q,R,E] = qr(Theta_P,0);
% independent_cols = E(1:rank(Theta_P));
% Theta_P = Theta_P(:, independent_cols);




% lambda_P = [0.5,0.05,0.05];
% 
% for i = 1:3
% Xi_P(:,i) = sparsifyDynamics(Theta_P, dX_train(:,i), lambda_P(i), 10);
% end




lambda_P = [0.3,0.3,0.3,0.6e-9];
Xi_P = sparsifyDynamics(Theta_P, dX_train, lambda_P, 10);






fprintf('\nSINDy Coefficients (Xi_P) for [p1_dot, p2_dot, p3_dot] (lambda = %.2f):\n', lambda_P);




figure;
imagesc(Xi_P);
axis tight
colormap(flipud(gray));
colorbar;
% Axis labels
xlabel('State Derivative');
ylabel('Library Term Index');
% X-axis ticks
xticks(1:3)
xticklabels({'$\dot{p}_1$','$\dot{p}_2$','$\dot{p}_3$'})
set(gca,'TickLabelInterpreter','latex')
% Title
title(['SINDy Coefficients ($\lambda = ', num2str(lambda_P), '$)'], ...
      'Interpreter','latex')
set(gca,'FontSize',12,'LineWidth',1)






%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% FIX: EXTRACT BASELINE DATA FOR PLOTTING & INITIAL SINDy %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% Use the data from the first run (Run 1, which had a baseline IC near 60 degrees)
% This provides the necessary variables (t, X_sub, s_input, etc.) that the 
% subsequent SINDy and plotting blocks implicitly expect.


test_data = simulation_data{end}; 


% 1. Time vector for plotting derivatives
t = test_data.t;


% 2. True state and derivative arrays (ONLY for the derivative comparison plot)
X_test = test_data.vsol(:, [21:23,9]); 
dX_test = test_data.X_dot_analytical(:, [21:23,9]);


% 3. Inputs for the forced integration comparison plot setup
s_input = test_data.vsol(:, 9);
s_dot_input = test_data.vsol(:, 19);
U_input = test_data.vsol(:, 24);


% 4. True pressures for the final trajectory plot
p1_true = X_test(:, 1); 
p2_true = X_test(:, 2); 
p3_true = X_test(:, 3);
s_true = X_test(:, 4);


fprintf('\nVariables for plotting (t, p1_true, etc.) are now loaded from simulation run 1.\n');


Theta_test = poolData_Hydraulic_P_only(X_test, s_dot_input, U_input, param);


% Theta_test = Theta_test(:, independent_cols);


% 1. Calculate the SINDy Derivative Prediction (optional check)
X_dot_SINDy = Theta_test * Xi_P;


figure(15); % Reuse Figure 15 for derivative check (now 3 plots)


% True Derivatives (Analytical)
p1_dot_true = dX_test(:, 1);
p2_dot_true = dX_test(:, 2);
p3_dot_true = dX_test(:, 3);
s_dot_true = dX_test(:, 4);


% SINDy Predicted Derivatives
p1_dot_sindy = X_dot_SINDy(:, 1);
p2_dot_sindy = X_dot_SINDy(:, 2);
p3_dot_sindy = X_dot_SINDy(:, 3);
s_dot_sindy = X_dot_SINDy(:, 4);


% Subplot 1: Pressure P1 Rate
subplot(4, 1, 1);
plot(t, p1_dot_true, 'k', 'linewidth', 2);
hold on;
plot(t, p1_dot_sindy, 'r--', 'linewidth', 1.5);
grid on; box on;
ylabel('$\dot{p}_1$ (Pa/s)','Interpreter','latex');
legend('True $\dot{p}_1$', 'SINDy $\dot{p}_1$', 'location', 'best', 'Interpreter', 'latex');
title('Pressure Derivative Comparison');


% Subplot 2: Pressure P2 Rate
subplot(4, 1, 2);
plot(t, p2_dot_true, 'k', 'linewidth', 2);
hold on;
plot(t, p2_dot_sindy, 'r--', 'linewidth', 1.5);
grid on; box on;
ylabel('$\dot{p}_2$ (Pa/s)','Interpreter','latex');
legend('True $\dot{p}_2$', 'SINDy $\dot{p}_2$', 'location', 'best', 'Interpreter', 'latex');


% Subplot 3: Pressure P3 Rate
subplot(4, 1, 3);
plot(t, p3_dot_true, 'k', 'linewidth', 2);
hold on;
plot(t, p3_dot_sindy, 'r--', 'linewidth', 1.5);
grid on; box on;
xlabel('Time, $t$ (s)','Interpreter','latex');
ylabel('$\dot{p}_3$ (Pa/s)','Interpreter','latex');
legend('True $\dot{p}_3$', 'SINDy $\dot{p}_3$', 'location', 'best', 'Interpreter', 'latex');


subplot(4, 1, 4);
plot(t, s_dot_true, 'k', 'linewidth', 2);
hold on;
plot(t, s_dot_sindy, 'r--', 'linewidth', 1.5);
grid on; box on;
xlabel('Time, $t$ (s)','Interpreter','latex');
ylabel('$\dot{s}$ (Pa/s)','Interpreter','latex');
legend('True $\dot{s}$', 'SINDy $\dot{s}$', 'location', 'best', 'Interpreter', 'latex');




% --- SINDy ODE Function Definition (3-State System) ---
function X_dot_sindy_predict = sindy_ode_func_P(t, X_current, Xi_P, param, sd_fun, u_fun,independent_cols)
    
    % Y_current is a column vector [p1; p2; p3] from the solver
    
    % 1. Retrieve true mechanical and control inputs at time t
     sd_current = sd_fun(t);
    U_current = u_fun(t);
    
    % 2. Create the Theta library (1 x N_terms)
    X_row = X_current'; % Convert to row vector for poolData
    % Note: s_current, sd_current, U_current are scalars here
    Theta_current = poolData_Hydraulic_P_only(X_row, sd_current, U_current, param);
    % Theta_current = Theta_current(:, independent_cols);
    
    % 3. Calculate the derivative vector
    X_dot_sindy_row = Theta_current * Xi_P; 
    
    % 4. Return as a column vector
    X_dot_sindy_predict = X_dot_sindy_row'; 
    
end




% --- Integration Setup: Solving the Coupled (p1, p2, p3) System ---


% 1. Create Interpolation Functions for Forcing Inputs (s, s_dot, U)
t_sim = test_data.t; 
%s_fun    = @(tt) interp1(t_sim, s_input,     tt, 'pchip');
sd_fun   = @(tt) interp1(t_sim, s_dot_input, tt, 'pchip');
u_fun    = @(tt) interp1(t_sim, U_input,     tt, 'pchip');



% 2. Wrap the Function for the ODE Solver
sindy_func_wrapped_P = @(tt, X) sindy_ode_func_P(tt, X, Xi_P, param, sd_fun, u_fun, independent_cols);


% 3. Initial Conditions
X0_sindy = X_test(1, :)'; % [s(0);p1(0); p2(0); p3(0)]


% 4. Integrate the 3-state system
fprintf('\nStarting ODE Integration of SINDy Pressure Model...\n');
tic
options = odeset('MaxStep', dt, 'RelTol', 1e-6, 'AbsTol', 1e-8);
[t_sindy, vsol_sindy_P] = ode15s(sindy_func_wrapped_P, t_span, X0_sindy, options);
toc


% --- Plotting State Trajectory Comparison ---


p1_sindy = vsol_sindy_P(:, 1);
p2_sindy = vsol_sindy_P(:, 2);
p3_sindy = vsol_sindy_P(:, 3);
s_sindy = vsol_sindy_P(:, 4);




figure(); % Reuse Figure 16 for the trajectory comparison (now 3 plots)


% Subplot 1: Pressure P1 (p1)
% subplot(4, 1, 2);
plot(t_sindy, p1_true / 1e6, 'k', 'linewidth', 2); 
hold on;
plot(t_sindy, p1_sindy / 1e6, 'r--', 'linewidth', 1.5); 
grid on; box on;
ylabel('$p_1$ (MPa)','Interpreter','latex'); 
legend('True $p_1$', 'SINDy $p_1$', 'location', 'best', 'Interpreter', 'latex');
title('3-State Hydraulic SINDy Trajectories');


figure();
% Subplot 2: Pressure P2 (p2)
% subplot(4, 1, 3);
plot(t_sindy, p2_true / 1e6, 'k', 'linewidth', 2); 
hold on;
plot(t_sindy, p2_sindy / 1e6, 'r--', 'linewidth', 1.5);
grid on; box on;
ylabel('$p_2$ (MPa)','Interpreter','latex');
legend('True $p_2$', 'SINDy $p_2$', 'location', 'best', 'Interpreter', 'latex');

figure();
% Subplot 3: Pressure P3 (p3)
% subplot(4, 1, 4);
plot(t_sindy, p3_true / 1e6, 'k', 'linewidth', 2); 
hold on;
plot(t_sindy, p3_sindy / 1e6, 'r--', 'linewidth', 1.5);
grid on; box on;
xlabel('Time, $t$ (s)','Interpreter','latex');
ylabel('$p_3$ (MPa)','Interpreter','latex');
legend('True $p_3$', 'SINDy $p_3$', 'location', 'best', 'Interpreter','latex');


figure();
% subplot(4, 1, 1);
plot(t_sindy, s_true, 'k', 'linewidth', 2); 
hold on;
plot(t_sindy, s_sindy, 'r--', 'linewidth', 1.5); 
grid on; box on;
ylabel('$s$ (m)','Interpreter','latex'); 
legend('True $s$', 'SINDy $s$', 'location', 'best', 'Interpreter', 'latex');
title('3-State Hydraulic SINDy Trajectories');




%% 4. Calculate and Display Performance Metrics


% --- Data for all three states ---
P_true = [p1_true, p2_true, p3_true];
P_sindy = [p1_sindy, p2_sindy, p3_sindy];
state_names = {'p1', 'p2', 'p3'};


fprintf('\n--- Performance Evaluation ---\n');


% Initialize table for results
T = table('Size', [3, 2], ...
          'VariableTypes', {'double', 'double'}, ...
          'VariableNames', {'RMSE', 'NRMSE'});


for i = 1:3
    p_true = P_true(:, i);
    p_sindy = P_sindy(:, i);
    
    % 1. Calculate Standard RMSE
    N = length(p_true);
    rmse = sqrt(sum((p_true - p_sindy).^2) / N);
    
    % 2. Calculate Range
    p_range = max(p_true) - min(p_true);
    
    % 3. Calculate Percentage RMSE
    nrmse = (rmse / p_range) * 100;
    
    T.RMSE(i) = rmse;
    T.NRMSE(i) = nrmse;
end


% Display Results
T.Properties.RowNames = state_names;
disp(T);




%% 5. Generate Parity Plot


figure(17);
tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
set(gcf, 'Position', [100, 100, 1200, 400]); % Wider figure


% Units for Plotting (MPa)
unit_conversion = 1e-6; 
unit_label = '(MPa)';


for i = 1:3
    p_true_MPa = P_true(:, i) * unit_conversion;
    p_sindy_MPa = P_sindy(:, i) * unit_conversion;
    
    % Determine the global min/max for the axes limits
    p_min = min([p_true_MPa; p_sindy_MPa]);
    p_max = max([p_true_MPa; p_sindy_MPa]);
    p_lim_min = floor(p_min / 0.5) * 0.5; % Round to nearest 0.5 for clean axes
    p_lim_max = ceil(p_max / 0.5) * 0.5;
    
    nexttile;
    
    % Scatter plot of predicted vs true values
    scatter(p_true_MPa, p_sindy_MPa, 10, 'filled', 'MarkerFaceAlpha', 0.5, 'DisplayName', 'SINDy Prediction');
    hold on;
    
    % Add the line of parity (y=x)
    plot([p_lim_min, p_lim_max], [p_lim_min, p_lim_max], 'k--', 'LineWidth', 2, 'DisplayName', 'Perfect Agreement');
    
    hold off;
    axis equal;
    box on;
    grid on;
    
    % Set axis limits
    xlim([p_lim_min, p_lim_max]);
    ylim([p_lim_min, p_lim_max]);
    
    % Labels and Title
    xlabel(['True ', state_names{i}, ' ', unit_label], 'Interpreter', 'latex');
    ylabel(['SINDy Predicted ', state_names{i}, ' ', unit_label], 'Interpreter', 'latex');
    title(['Parity Plot for ', state_names{i}], 'Interpreter', 'latex');
    
    if i == 1
        % Add legend to the first subplot only
        legend('Location', 'northwest', 'Interpreter', 'latex');
    end
end


sgtitle('SINDy Model Parity Plots (Predicted vs. True States)', 'FontSize', 14);






%% SINDy-Based MHE for Hydraulics: Full Estimation & Comparison
% States: [p1, p2, p3,s, pP]


%% 1. Parameters and Solver Setup
n_x = 5; n_y = 4; n_u = 1; H = 25; Ts = 0.001;
y_dist_sigma = 0.001;


Qinv = diag([1e-9, 1e-9, 1e-9, 1e5, 1e-11]); % Process noise
% if y_dist_sigma > eps
%     Rinv = 1/(y_dist_sigma)^2*eye(n_y);
% else
Rinv = diag([1e-10, 1e-10, 1e-10, 1e4]);
% end
Pinv = diag([1e-6, 1e-6, 1e-6,1, 1e-1]); % High penalty on changing


% Symbolic Variables
xhat = SX.sym('xhat', n_x*(H+1));
w    = SX.sym('w', n_x*H);
v    = SX.sym('v', n_y*(H+1));
x_priori = SX.sym('x_prior', n_x);
p_nlp = SX.sym('p_nlp', n_y*(H+1) + n_u*H + n_x);


x_prior = p_nlp(end-n_x+1 : end);


% Objective and Constraints
obj = cost_function(H, w, v, n_x, n_y, xhat, x_prior, Qinv, Rinv, Pinv);
con = constraints_function(H, xhat, p_nlp, w, v, n_x, n_u, n_y, Ts, Xi_P, param);


con_ub = zeros(H*n_x + (H+1)*n_y, 1);
con_lb = zeros(H*n_x + (H+1)*n_y, 1);
nlp = struct('x', [xhat; w; v], 'f', obj, 'g', con, 'p', p_nlp);
opts.ipopt.print_level = 0; 
opts.print_time = false;
opts.ipopt.max_iter = 1500;
opts.ipopt.tol = 1e-7; 
opts.ipopt.acceptable_tol = 1e-6; 
opts.ipopt.mu_strategy = 'adaptive'; 
solver = nlpsol('solver', 'ipopt', nlp, opts);


%% 2. Estimation Loop
t_sim = test_data.t;
Tsteps = length(t_sim) - H - 1;
mhe_est_history = zeros(n_x, Tsteps);
pP_guess = 6.5e6;


% Initial Guess [p1; p2; p3; pP_guess]
x0_guess = [test_data.vsol(1, [21:23,9])'; pP_guess]; % Initial pP guess at 6.5MPa
optvar_init = [repmat(x0_guess, H+1, 1); zeros(n_x*H + n_y*(H+1), 1)];


% Physical Bounds for Hydraulic States
p_min = 0.2e6;  % Minimum pressure p1 p2 p3
p_max = 20e6;   % Maximum pressure (System Relief)
pP_min = 5e6;   % Supply pressure lower bound
pP_max = 12e6;  % Supply pressure upper bound
s_min = 1.5;
s_max = 2.15;


% Per-step state bounds [p1; p2; p3; pP]
x_lb = [p_min; p_min; p_min; s_min; pP_min];
x_ub = [p_max; p_max; p_max; s_max; pP_max];


% Disturbance bounds (Noise)
w_lim = [1e5; 1e5; 1e5; 5e-3; 5e3];  % much tighter for pP
v_lim =  [1e5; 1e5; 1e5; 5e-3]; % Measurement noise limit (Pa)


% Full decision variable bounds: [xhat (H+1); w (H); v (H+1)]
lb = [repmat(x_lb, H+1, 1); -repmat(w_lim, H, 1); -repmat(v_lim, H+1, 1)];
ub = [repmat(x_ub, H+1, 1); +repmat(w_lim, H, 1); +repmat(v_lim, H+1, 1)];


current_x_prior = x0_guess;


fprintf('Running MHE Analysis...\n');
for t = 1:Tsteps
    % Window Slicing
    y_window = test_data.vsol(t:t+H, [21:23,9])'; 
    u_window = test_data.vsol(t:t+H-1, 24)';
    
    p_in = [y_window(:); u_window(:); current_x_prior];
    
    % Solve
    % Inside the estimation loop
    res = solver('x0', optvar_init, ...
             'lbx', lb, 'ubx', ub, ... % enforce your state/noise limits
             'lbg', 0, 'ubg', 0, ...
             'p', p_in);
    sol = full(res.x);
    
    current_x_prior = sol(n_x+1 : 2*n_x);


    % Extract latest (k=H) state
    mhe_est_history(:, t) = sol(H*n_x+1 : (H+1)*n_x);
    optvar_init = sol; % Warmstart
end



t_vec = t_sim(1:Tsteps);

% Identify intervals where U is zero (Unobservable regions)
U_is_zero = abs(test_data.vsol(1:Tsteps, 24)) < 1e-2;
changes = diff([0; U_is_zero; 0]);
start_indices = find(changes == 1);
end_indices = find(changes == -1) - 1;


figure('Color', 'w', 'Name', 'Parameter Estimation', 'Position', [150, 200, 800, 400]);
ax_pp = axes; hold on;
plot_colors = [0, 0.45, 0.74];

% Add Shading for U = 0
for i = 1:length(start_indices)
    patch(ax_pp, [t_vec(start_indices(i)) t_vec(end_indices(i)) t_vec(end_indices(i)) t_vec(start_indices(i))], ...
        [-1e10 -1e10 1e10 1e10], ... 
        [0.85 0.9 0.95], 'EdgeColor', 'none', 'FaceAlpha', 0.6, ...
        'HandleVisibility', 'off');
end
% Plot pP Data
plot(t_vec, mhe_est_history(5,:)/1e6, 'Color', plot_colors, 'LineWidth', 1.7, 'DisplayName', 'MHE Estimate');
yline(param.pP/1e6, 'r--', 'LineWidth', 1.6, 'DisplayName', 'True Value');
% Formatting
ylim([pP_min/1e6 - 0.5, pP_max/1e6 + 0.5]); 
xlim([t_vec(1), t_vec(end)]);
ylabel('$p_P$ (MPa)', 'Interpreter', 'latex', 'FontSize', 12);
xlabel('Time (s)', 'Interpreter', 'latex', 'FontSize', 12);
title('\textbf{Supply Pressure Identification}', 'Interpreter', 'latex', 'FontSize', 14);
grid on; box on;
legend('Interpreter', 'latex', 'Location', 'northeast');



% Pressure Plots
figure('Color', 'w', 'Name', 'State Tracking', 'Position', [960, 50, 800, 900]);
% Titles and State Mapping
states = {'p_1', 'p_2', 'p_3'};
indices = [21, 22, 23]; % Column indices in vsol


for i = 1:3
    % ax_s(i) = subplot(3,1,i);
    figure();
    p_true = test_data.vsol(1:Tsteps, indices(i))/1e6;
    p_est  = mhe_est_history(i,:)/1e6;
    
    plot(t_vec, p_true, 'r-', 'LineWidth', 1.5); hold on;
    plot(t_vec, p_est, 'Color', plot_colors, 'LineWidth', 1.5);
    
    xlabel('Time (s)', 'Interpreter', 'latex');
    xlim([t_vec(1), t_vec(end)]);
    ylabel(['$', states{i}, '$ (MPa)'], 'Interpreter', 'latex', 'FontSize', 12);
    title(['\textbf{p', num2str(i), ' }'], 'Interpreter', 'latex');
    grid on;
    legend({'True', 'MHE Est'}, 'Interpreter', 'latex');
end




%S Plot
    figure();
    s_true = test_data.vsol(1:Tsteps, 9);
    s_est  = mhe_est_history(4,:);
    
    plot(t_vec, s_true, 'r-', 'LineWidth', 1.8); hold on;
    plot(t_vec, s_est, 'Color', plot_colors, 'LineWidth', 1.5);
    xlabel('Time (s)', 'Interpreter', 'latex');
    ylabel(['$', 's', '$'], 'Interpreter', 'latex', 'FontSize', 12);
    title(['\textbf{s', ' }'], 'Interpreter', 'latex');
    grid on;
    legend({'True', 'MHE Est'}, 'Interpreter', 'latex');



%% --- FUNCTIONS ---


function obj = cost_function(H, w, v, n_x, n_y, xhat, x_prior, Qinv, Rinv, Pinv)
    %obj = 0;
    obj = (xhat(1:n_x) - x_prior)' * Pinv * (xhat(1:n_x) - x_prior);
    for k = 1:H
        wk = w((k-1)*n_x+1 : k*n_x);
        obj = obj + wk' * Qinv * wk;
    end
    for k = 0:H
        vk = v(k*n_y+1 : (k+1)*n_y);
        obj = obj + vk' * Rinv * vk;
    end
end


function con = constraints_function(H, xhat, p_nlp, w, v, n_x, n_u, n_y, Ts, Xi_P, param)
    con = [];
    y_meas = p_nlp(1 : n_y*(H+1));
    u_meas = p_nlp(n_y*(H+1)+1 : end);

    for k = 1:H
        xk = xhat((k-1)*n_x+1 : k*n_x);
        xkp1 = xhat(k*n_x+1 : (k+1)*n_x);
        uk = u_meas((k-1)*n_u+1 : k*n_u);
        wk = w((k-1)*n_x+1 : k*n_x);
        
        % xk_pred = system_discrete_MHE(Ts, xk, uk);

        % Heun's method (trapezoidal rule, 2nd order)
        Theta_k = poolData_CasADi(xk, uk, param);
        xdot_k = (Theta_k * Xi_P)';                    % derivative at current point
        
        % Predictor (Euler)
        xk_pred = xk + Ts * [xdot_k; 0];
        
        % % Corrector: evaluate derivative at predicted point
        % Theta_pred = poolData_CasADi(x_pred, uk, param);  % note: uk is same over step
        % pdot_pred = (Theta_pred * Xi_P)';
        % 
        % % Average the two derivatives
        % pdot_avg = 0.5 * (pdot_k + pdot_pred);
        % xk_pred = xk + Ts * [pdot_avg; 0];
        
        con = [con; xkp1 - xk_pred - wk];
    end

    for k = 0:H
        xk = xhat(k*n_x+1 : (k+1)*n_x);
        yk = y_meas(k*n_y+1 : (k+1)*n_y);
        vk = v(k*n_y+1 : (k+1)*n_y);
        con = [con; yk - xk(1:4) - vk];
    end
end

% function xdot = system_MHE(~, x, u)
%     % x = [p1; p2; p3; pP]
%     % u = [s; sd; U]
%     Theta = poolData_CasADi(x, u, param);   % same library as in constraints
%     pdot  = (Theta * Xi_P)';                % 3×1
%     pPdot = 0;                              % pP constant (or very slow)
%     xdot  = [pdot; pPdot];
% end
% 
% function x_new = system_discrete_MHE(delta, z, u)
%     % Core: Runge Kutta 6th order procedure, cf. Butcher Block
%     k1 = delta*system_MHE(0,z,u);
%     k2 = delta*system_MHE(0,z+k1/4,u);
%     k3 = delta*system_MHE(0,z+3/32*k1+9/32*k2,u);
%     k4 = delta*system_MHE(0,z+1932/2197*k1-7200/2197*k2+7296/2197*k3,u);
%     k5 = delta*system_MHE(0,z+439/216*k1-8*k2+3680/513*k3-845/4104*k4,u);
%     k6 = delta*system_MHE(0,z-8/27*k1+2*k2-3544/2565*k3+1859/4104*k4-11/40*k5,u);
%     K  = [k1, k2, k3, k4, k5, k6];
%     gamma   = [16/135, 0, 6656/12825, 28561/56430, -9/50, 2/55];
%     x_new   = z+K*gamma';
% end


function Theta = poolData_CasADi(x, u, p)
    p1 = x(1); p2 = x(2); p3 = x(3); s =x(4); pP = x(5);
    U = u(1);
    
    l2 = fmax(0, fmin(p.l_cyl, s - p.c1 - p.c2));
    l3 = (p.l_cyl - l2);
    inv_V1 = 1/p.Vh1;
    inv_V2 = 1/(p.Vh2 + p.As2*l2);
    inv_V3 = 1/(p.Vh3 + p.As3*l3);

    dp_P1 = pP - p1; dp_1T = p1 - p.pT; dp_3T = p3 - p.pT;
    dp_P3 = pP - p3; dp_12 = p1 - p2;
    Up = fmax(U, 0); Un = fmin(U, 0);

    Theta = [p2, p3, ...
             Up * sqrt(abs(dp_P1)+1e-4)*sign(dp_P1)*inv_V1, ...
             Up * sqrt(abs(dp_3T)+1e-4)*sign(dp_3T)*inv_V3, ...
             Up*dp_P1*inv_V1, Up*dp_3T*inv_V3, ...
             Un * sqrt(abs(dp_1T)+1e-4)*sign(dp_1T)*inv_V1, ...
             Un * sqrt(abs(dp_P3)+1e-4)*sign(dp_P3)*inv_V3, ...
             Un*dp_1T*inv_V1, Un*dp_P3*inv_V3, ...
             sqrt(abs(dp_12)+1e-4)*sign(dp_12)*inv_V1, ...
             sqrt(abs(dp_12)+1e-4)*sign(dp_12)*inv_V2, ...
             dp_12*inv_V1, dp_12*inv_V2, ...
             p1*p2, p2*p3, p1^2, p2^2, p1*inv_V2, p2*inv_V3];
end


