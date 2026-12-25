function Proposed_Main(mode,configure)
% Dynamic event-triggered consensus with a Chebyshev neural network.
% Proposed_Main runs the full 360 s experiment and exports the local results.
% Proposed_Main(1) initializes the model workspace and saves the model.
% Proposed_Main(2,configure) applies P = configure(P) before parameter refresh.
% Use an independent copy for each scenario. F1-F4 correspond to columns 1-4.

if nargin == 0, clc; end

RUN_MODE = 2;
if nargin >= 1 && ~isempty(mode), RUN_MODE = mode; end

if ~ismember(RUN_MODE,[1 2])
    error('RUN_MODE must be 1 or 2.');
end

P.profile = 'dynamic_manual';

% Rows receive, columns send. Only F1 has direct access to L.
P.A = [0 1 0 0;
       1 0 1 0;
       1 1 0 0;
       1 0 0 0];

P.B = diag([1 0 0 0]);
P.p = 2;
P.xmax = [0.30;0.35;0.30;0.25;0.25;0.25];
P.nn_enabled = 1;

P.r = 1.3;
P.k1 = [3.6 3.6 3.6 3.6];
P.epsilon_r = 0.1;

P.Theta_gain = 4;
P.l_H = 90;
P.xi = 0.03;
P.gamma_v = 0.5;
P.vhat0 = 0.03;
P.eps_H = 0.1;
P.eps_v = 1;

P.eta = 10;
P.beta1 = 0.001;
P.beta2 = 0.7;
P.beta3 = 0.0001;
P.kappa = 0.05;
P.delta_1 = 2.2e-4;
P.c_delta = 0.3;
P.mu_1 = 0.02;
P.k_delta = 1;
P.epsilon_delta = 0.01;
P.epsilon_t = 1e-5;
P.lambda_q = 10;
P.zeta_0 = 2e-1;
P.event_enabled = 1;

P.u_max = 0.2;
P.h_des = 0.12;
P.L_fraction = 0.30;
P.c_channel = [0.30 0.30 0.30 0.30];
P.theta_s = [0.5 0.5 0.5 0.2];
P.nu_H = [0.25 0.25 0.25 0.25];
P.lambda0_proof = [0.884 0.872 0.860 0.386];

P.J = cat(3, ...
    diag([5.1 4.8 5.0]), ...
    diag([4.9 4.9 5.1]), ...
    diag([5.0 5.2 5.1]), ...
    diag([4.8 5.1 4.9]));

P.Delta_J = cat(3, ...
    diag([0.10 -0.08 0.06]), ...
    diag([-0.08 0.08 0.06]), ...
    diag([0.08 0.08 -0.06]), ...
    diag([-0.07 0.08 0.05]));

P.j_lower = 4.6;
P.j_upper = 5.4;

P.Gamma0 = [0.8 0.6 0.5 0.7;
            0.7 0.8 0.8 0.6;
            0.8 0.7 0.6 0.7];
P.Gamma = P.Gamma0;

% Time-varying actuator bias and disturbance torque in N m.
P.U_b0 = 1e-3*[0.2 -0.3 -0.2 0.1;
                  -0.3 -0.2 -0.2 -0.3;
                   0.1 0.3 0.2 0.1];

P.U_ba = 1e-3*[0.3 0.1 0.2 0.3;
                      0.1 0.3 0.2 0.1;
                      0.2 0.3 0.1 0.2];

P.nu_b = [0.2 0.1 0.1 0.2;
               0.1 0.2 0.3 0.2;
               0.2 0.1 0.3 0.2];

P.phi_b = [pi/2 0 0 pi/2;
                pi/2 pi/2 pi/2 0;
                pi pi 3*pi/2 pi];

P.D_0_dist = 1e-3*[2 1 3 2;
                          1 2 2 1;
                          2 1 2 3];

P.D_a_dist = 1e-3*[1 2 3 1;
                              2 1 1 2;
                              1 2 1 3];

P.nu_d = [0.1 0.2 0.1 0.2;
                      0.2 0.1 0.1 0.2;
                      0.1 0.2 0.2 0.1];

P.phi_d = [0 pi/2 pi/2 0;
                       pi/2 0 pi/2 0;
                       0 pi/2 0 pi/2];

P.leader_offset = [3;5;-2]*1e-3;
P.leader_amp = [2;3;1]*1e-3;
P.leader_freq = [0.1;0.2;0.1];
P.leader_phase = [0;0;pi/2];

% MRP is dimensionless. Angular velocity is in rad/s.
P.Sigma_0 = [0.15 0.08 -0.09 0.12;
             0.22 0.18 0.12 -0.13;
            -0.15 -0.13 0.18 0.15];

P.Omega_0 = [0.15 -0.14 0.16 -0.13;
            -0.08 0.11 0.12 -0.17;
             0.12 0.13 -0.07 0.12];

P.stop_time = 360;
P.max_step = 1e-3;
P.rel_tol = 1e-6;
P.abs_tol = 1e-8;
P.mean_recorded_length = 30;
% Apply the actual plant and controller settings before deriving dependent quantities.
if nargin >= 2 && ~isempty(configure)
    validateattributes(configure,{'function_handle'},{'scalar'});
    P = configure(P);
end
P = refresh_parameters_local(P);

root = fileparts(mfilename('fullpath'));
model = 'Proposed';
modelFile = fullfile(root,[model '.slx']);

if ~isfile(modelFile)
    error(['Model missing: ' modelFile newline ...
           'Keep the main function, both tools and Proposed.slx in the same folder.']);
end

if ~bdIsLoaded(model)
    load_system(modelFile);
end
assert(strcmpi(get_param(model,'FileName'),modelFile), ...
    'Close the model loaded from the other folder and run this main function again.');

mw = get_param(model,'ModelWorkspace');
assignin(mw,'P',P);

set_param(model, ...
    'StopTime',num2str(P.stop_time,17), ...
    'MaxStep',num2str(P.max_step,17), ...
    'RelTol',num2str(P.rel_tol,17), ...
    'AbsTol',num2str(P.abs_tol,17));

save_system(model);
if nargin == 0 && usejava('desktop'), open_system(model); end

fprintf('\n============================================================\n');
fprintf('Parameters saved in Proposed.slx.\n');
fprintf('Number of followers N = %d\n',P.N);
fprintf('Chebyshev order p = %d, basis size m = %d, weight state size = %d\n', ...
        P.p,P.m,3*P.m);
fprintf('k1 = %s\n',mat2str(P.k1));
fprintf('Online denominator D = %s, offline lower requirement L_req = %s\n',mat2str(P.D,10),mat2str(P.L_req,10));
fprintf('StopTime = %.6g s, MaxStep = %.6g s\n',P.stop_time,P.max_step);

switch RUN_MODE
    case 1
        fprintf('Mode 1: Parameters initialized.\n');
        fprintf('The model is ready to run in Simulink.\n');

    case 2
        fprintf('Mode 2: Full experiment.\n');
        fprintf('Running simulation, analysis, plotting and export.\n');
        result = Proposed_experiment_Tools('run',P);
end
fprintf('============================================================\n\n');

end

function P = refresh_parameters_local(P)
% Recompute inertia, network weights, controller parameters and sampled initial states.

validateattributes(P.p,{'numeric'},{'scalar','integer','positive','finite'});

P.N = size(P.A,1);
validateattributes(P.A,{'numeric'},{'real','finite','nonnegative','size',[4 4]},'Main','P.A');
validateattributes(P.B,{'numeric'},{'real','finite','nonnegative','size',[4 4]},'Main','P.B');
assert(isequal(size(P.A),[P.N P.N]),'P.A must be N by N.');
assert(isequal(size(P.B),[P.N P.N]),'P.B must have the same dimensions as P.A.');
assert(P.N==4 && all(isfinite(P.A),'all') && all(P.A>=0,'all'), ...
    'Use four followers and nonnegative graph weights with a weighted mean at each neighbor input.');
assert(all(sum(P.A,2)>0),'Every follower must have a follower neighbor.');
assert(all(diag(P.A)==0),'Self-loops in P.A are prohibited.');
assert(isequal(P.B,diag(diag(P.B))),'P.B must be a diagonal pinning matrix.');

assert(isequal(size(P.Sigma_0),[3 P.N]),'P.Sigma_0 must be 3 by N.');
assert(isequal(size(P.Omega_0),[3 P.N]),'P.Omega_0 must be 3 by N.');

matrixFields = {'Gamma0','Gamma','Sigma_0','Omega_0','U_b0','U_ba','nu_b','phi_b', ...
    'D_0_dist','D_a_dist','nu_d','phi_d'};
for k = 1:numel(matrixFields)
    validateattributes(P.(matrixFields{k}),{'numeric'}, ...
        {'real','finite','size',[3 P.N]},'Main',matrixFields{k});
end

assert(all(P.Gamma0>0,'all') && all(P.Gamma>0,'all'),'Nominal and actual actuator effectiveness must be positive.');
for key = {'J','Delta_J'}
    validateattributes(P.(key{1}),{'numeric'},{'real','finite','size',[3 3 P.N]},'Main',key{1});
end
for key = {'h_des','L_fraction','u_max','epsilon_r','kappa','epsilon_delta','epsilon_t','max_step','stop_time'}
    validateattributes(P.(key{1}),{'numeric'},{'real','scalar','positive','finite'},'Main',key{1});
end
rowFields = {'k1','c_channel','theta_s','nu_H','lambda0_proof'};
for k = 1:numel(rowFields)
    validateattributes(P.(rowFields{k}),{'numeric'}, ...
        {'real','positive','finite','size',[1 P.N]},'Main',rowFields{k});
end

legacy = {'lambda_lower','lambda_upper','lambda0','rho_lambda'};
if isfield(P,'D') && all(isfield(P,legacy)) && isequal(P.lambda_lower,P.D) ...
        && isequal(P.lambda0,(P.lambda_lower+P.lambda_upper)/2) ...
        && isequal(P.rho_lambda,(P.lambda_upper-P.lambda_lower)/2)
    P = rmfield(P,legacy);
end

P.d = sum(P.A,2).' + diag(P.B).';
P.D0 = (P.d .* min(P.Gamma0,[],1)) * P.h_des;
P.D  = (P.d .* min(P.Gamma, [],1)) * P.h_des;
paperD = [0.168 0.144 0.120 0.072];
if P.h_des==0.12 && isequal(P.d,[2 2 2 1]) ...
        && isequal(min(P.Gamma0,[],1),[0.7 0.6 0.5 0.6]) ...
        && isequal(max(P.Gamma0,[],1),[0.8 0.8 0.8 0.7]) ...
        && all(abs(P.D0-paperD)<=eps(paperD))
    P.D0 = paperD;
    if isequal(P.Gamma,P.Gamma0) && all(abs(P.D-paperD)<=eps(paperD))
        P.D = paperD;
    end
end
P.L  = P.L_fraction * P.D0;
P.U  = 1.05 * (P.d .* max(P.Gamma0,[],1));
P.L_req = max(P.L, P.c_channel .* P.D);
P.rho_lambda_ub = max(abs(P.lambda0_proof-P.L),abs(P.lambda0_proof-P.U));
for key = {'d','D0','D','L','U','L_req','rho_lambda_ub'}
    validateattributes(P.(key{1}),{'numeric'}, ...
        {'real','positive','finite','size',[1 P.N]},'Main',key{1});
end
P.m = 1 + 6*P.p;
P.barPhi = sqrt(P.m);
P.Hhat0 = zeros(3*P.m,1);
P.bar_delta2 = 1 + P.c_delta;
P.J_actual = P.J + P.Delta_J;

for i = 1:P.N
    assert(all(eig(P.J_actual(:,:,i))>0), ...
        'J_actual for F%d must be positive definite.',i);
end

[P.sigma_d,P.omega_d] = leader_reference_local(0,P);

P.e10 = zeros(3,P.N);
P.e20 = zeros(3,P.N);
for i = 1:P.N
    P.e10(:,i) = P.d(i)*P.Sigma_0(:,i) ...
               - P.Sigma_0*P.A(i,:).' ...
               - P.B(i,i)*P.sigma_d;

    P.e20(:,i) = P.d(i)*P.Omega_0(:,i) ...
               - P.Omega_0*P.A(i,:).' ...
               - P.B(i,i)*P.omega_d;
end

P.s0 = P.e20 + P.r*P.e10;

P.q0 = zeros(1,P.N);
for i = 1:P.N
    delta2 = 1 + P.c_delta ...
        - P.c_delta*tanh(P.mu_1/( ...
        P.k_delta*norm(P.e10(:,i)) + norm(P.e20(:,i)) + P.epsilon_delta));

    P.q0(i) = -delta2*(P.delta_1*sum(P.s0(:,i).^2) + P.epsilon_t);
end

P.h_required = P.h_des;
if ~isfield(P,'lambda_lower'), P.lambda_lower = P.D; end
if ~isfield(P,'lambda_upper'), P.lambda_upper = P.d.*max(P.Gamma,[],1); end
for k = 1:2
    validateattributes(P.(legacy{k}),{'numeric'}, ...
        {'real','positive','finite','size',[1 P.N]},'Main',legacy{k});
end
for i = 1:P.N
    assert(abs(P.lambda_lower(i)-P.D(i))<=4*eps(P.D(i)), ...
        'Profile %s, F%d: stored denominator %.17g differs from D %.17g. Check the override order.', ...
        P.profile,i,P.lambda_lower(i),P.D(i));
end
if ~isfield(P,'lambda0'), P.lambda0 = (P.lambda_lower+P.lambda_upper)/2; end
if ~isfield(P,'rho_lambda'), P.rho_lambda = (P.lambda_upper-P.lambda_lower)/2; end
for k = 3:4
    validateattributes(P.(legacy{k}),{'numeric'}, ...
        {'real','nonnegative','finite','size',[1 P.N]},'Main',legacy{k});
end
end

function [sigma_d,omega_d] = leader_reference_local(t,P)

A = P.leader_amp;
w = P.leader_freq;
phi = P.leader_phase;

sigma_d = P.leader_offset + [A(1)*sin(w(1)*t + phi(1));
           A(2)*cos(w(2)*t + phi(2));
           A(3)*sin(w(3)*t + phi(3))];

dsigma_d = [ A(1)*w(1)*cos(w(1)*t + phi(1));
            -A(2)*w(2)*sin(w(2)*t + phi(2));
             A(3)*w(3)*cos(w(3)*t + phi(3))];

S = [0          -sigma_d(3)  sigma_d(2);
     sigma_d(3)  0          -sigma_d(1);
    -sigma_d(2)  sigma_d(1)  0];

B = (1-sigma_d.'*sigma_d)*eye(3) ...
    + 2*S + 2*(sigma_d*sigma_d.');

omega_d = 4*(B.')*dsigma_d/(1+sigma_d.'*sigma_d)^2;

end
