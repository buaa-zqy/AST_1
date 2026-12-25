function AETC_Main(mode,configure)
% Adaptive event-triggered control, Li et al. (2021), Design I.
% The source model carries the earlier 2020 label. The paper cites the 2021 issue.
% AETC_Main runs the full 360 s experiment and exports the local results.
% AETC_Main(1) initializes the model workspace and saves the model.
% AETC_Main(2,configure) applies P = configure(P) before parameter refresh.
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

P.AETC.Q = 1e-3*eye(6);
P.AETC.R = eye(3);
P.AETC.mu = 0.03;
P.AETC.epsilon_w = 0.0005;
P.AETC.smooth_w = 1;

P.AETC.a = 2;
P.AETC.b = 0.1;
P.AETC.alpha = 0.5;
P.AETC.p0 = ones(1,4);

P.event_enabled = 1;

P.AETC.Psi = 0.1;
P.AETC.Phi = 0.1;
P.AETC.Gamma_trigger = 0.1;
P.AETC.vartheta0 = 1e-5;
P.AETC.theta0 = 1e-5;
P.AETC.chi0 = 0.002;
P.AETC.lambda_vartheta = 0.01;
P.AETC.lambda_theta = 0.01;
P.AETC.lambda_chi = 0.01;

P.u_max = 0.2;
P.h_required = 0.12;

P.lambda_lower = [0.168 0.144 0.120 0.072];
P.lambda_upper = [1.60 1.60 1.60 0.70];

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

P.Gamma = [0.8 0.6 0.5 0.7;
           0.7 0.8 0.8 0.6;
           0.8 0.7 0.6 0.7];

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
model = 'AETC';
modelFile = fullfile(root,[model '.slx']);

if ~isfile(modelFile)
    error(['Model missing: ' modelFile newline ...
           'Keep the main function, both tools and AETC.slx in the same folder.']);
end

if ~bdIsLoaded(model)
    load_system(modelFile);
end

assert(strcmpi(get_param(model,'FileName'),modelFile),'A different copy of this model is already open.');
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
fprintf('Parameters saved in AETC.slx.\n');
fprintf('Number of followers N = %d\n',P.N);
fprintf('Li et al. (2021), Design I: nonlinear MRP dynamics, faults, saturation and asynchronous neighbor updates.\n');
fprintf('a=%g, b=%g, alpha=%g, mu=%g, boundary layer=%g\n',P.AETC.a,P.AETC.b,P.AETC.alpha,P.AETC.mu,P.AETC.epsilon_w);
fprintf('StopTime = %.6g s, MaxStep = %.6g s\n',P.stop_time,P.max_step);

switch RUN_MODE
    case 1
        fprintf('Mode 1: Parameters initialized.\n');
        fprintf('The model is ready to run in Simulink.\n');

    case 2
        fprintf('Mode 2: Full experiment.\n');
        fprintf('Running simulation, analysis, plotting and export.\n');
        result = AETC_experiment_Tools('run',P);
end
fprintf('============================================================\n\n');

end

function P = refresh_parameters_local(P)
% Recompute inertia, network weights, controller parameters and sampled initial states.

P.N = size(P.A,1);
assert(isequal(size(P.A),[P.N P.N]),'P.A must be N by N.');
assert(isequal(size(P.B),[P.N P.N]),'P.B must have the same dimensions as P.A.');
assert(P.N==4 && all(isfinite(P.A),'all') && all(P.A>=0,'all'), ...
    'Use four followers and nonnegative graph weights with a weighted mean at each neighbor input.');
assert(all(sum(P.A,2)>0),'Every follower must have a follower neighbor.');
assert(all(diag(P.A)==0),'Self-loops in P.A are prohibited.');
assert(isequal(P.B,diag(diag(P.B))),'P.B must be a diagonal pinning matrix.');

assert(isequal(size(P.Sigma_0),[3 P.N]),'P.Sigma_0 must be 3 by N.');
assert(isequal(size(P.Omega_0),[3 P.N]),'P.Omega_0 must be 3 by N.');

matrixFields = {'Gamma','U_b0','U_ba','nu_b','phi_b', ...
    'D_0_dist','D_a_dist','nu_d','phi_d'};
for k = 1:numel(matrixFields)
    assert(isequal(size(P.(matrixFields{k})),[3 P.N]), ...
        '%s must be 3 by N.',matrixFields{k});
end

rowFields = {'lambda_lower','lambda_upper'};
for k = 1:numel(rowFields)
    assert(isequal(size(P.(rowFields{k})),[1 P.N]), ...
        '%s must be 1 by N.',rowFields{k});
end

P.d = sum(P.A,2).' + diag(P.B).';
P.J_actual = P.J + P.Delta_J;

for i = 1:P.N
    assert(all(eig(P.J_actual(:,:,i))>0) && ...
        min(eig(P.J_actual(:,:,i)))>=P.j_lower && max(eig(P.J_actual(:,:,i)))<=P.j_upper, ...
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

P.AETC.Jref = mean(P.J,3);
P.AETC.A_lin = [zeros(3) eye(3)/4;zeros(3) zeros(3)];
P.AETC.B_lin = [zeros(3);P.AETC.Jref\eye(3)];
assert(isequal(size(P.AETC.Q),[6 6]) && min(eig((P.AETC.Q+P.AETC.Q')/2))>0);
assert(isequal(size(P.AETC.R),[3 3]) && isequal(P.AETC.R,eye(3)));
if exist('care','file') && license('test','Control_Toolbox')
    P.AETC.Pric = care(P.AETC.A_lin,P.AETC.B_lin,P.AETC.Q,P.AETC.R);
else
    H=[P.AETC.A_lin -P.AETC.B_lin*(P.AETC.R\P.AETC.B_lin');-P.AETC.Q -P.AETC.A_lin'];
    [V,D]=eig(H);V=V(:,real(diag(D))<0);assert(size(V,2)==6);
    P.AETC.Pric = real(V(7:12,:)/V(1:6,:));
end
P.AETC.Pric = (P.AETC.Pric+P.AETC.Pric')/2;
P.AETC.K = -(P.AETC.R\P.AETC.B_lin')*P.AETC.Pric;
ric=P.AETC.A_lin'*P.AETC.Pric+P.AETC.Pric*P.AETC.A_lin-P.AETC.Pric*P.AETC.B_lin*(P.AETC.R\P.AETC.B_lin')*P.AETC.Pric+P.AETC.Q;
P.AETC.riccati_residual = norm(ric,'fro');
assert(min(eig(P.AETC.Pric))>0 && P.AETC.riccati_residual<1e-10);
assert(max(real(eig(P.AETC.A_lin+P.AETC.B_lin*P.AETC.K)))<0);
for name={'a','b','alpha','mu','epsilon_w','vartheta0','theta0','chi0','lambda_vartheta','lambda_theta','lambda_chi'}
    validateattributes(P.AETC.(name{1}),{'numeric'},{'scalar','real','finite','positive'});
end
for name={'Psi','Phi','Gamma_trigger'}
    validateattributes(P.AETC.(name{1}),{'numeric'},{'scalar','real','finite','nonnegative'});
end
assert(isequal(size(P.AETC.p0),[1 P.N]) && all(isfinite(P.AETC.p0)) && all(P.AETC.p0>sqrt(P.AETC.Phi)/P.AETC.a));
assert(ismember(P.AETC.smooth_w,[0 1]) && ismember(P.event_enabled,[0 1]));
P.AETC.z0 = [P.e10;P.e20];
P.AETC.qsample0 = sum(P.AETC.z0.*(P.AETC.Pric*P.AETC.z0),1);
P.AETC.reference_torque_peak = 0;
for t=0:0.1:P.stop_time
    [~,wd]=leader_reference_local(t,P);
    [~,wp]=leader_reference_local(t+1e-4,P);
    [~,wm]=leader_reference_local(t-1e-4,P);
    torque=P.AETC.Jref*((wp-wm)/2e-4)+cross(wd,P.AETC.Jref*wd);
    P.AETC.reference_torque_peak=max(P.AETC.reference_torque_peak,norm(torque));
end
P.AETC.environment_bound=max(vecnorm(abs(P.U_b0)+P.U_ba+abs(P.D_0_dist)+P.D_a_dist));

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
