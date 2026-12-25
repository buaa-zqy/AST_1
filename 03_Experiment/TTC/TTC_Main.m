function [R,out] = TTC_Main(mode,configure)
% Time-triggered control, synchronous periodic sampling and zero-order hold.
% TTC_Main runs the full 360 s experiment and exports the local results.
% TTC_Main(1) initializes the model workspace and saves the model.
% TTC_Main(2,configure) applies P = configure(P) before parameter refresh.
% Use an independent copy for each scenario. F1-F4 correspond to columns 1-4.
% Default: P.TTC.f_c_Hz = 2.8. To run the 0.5 Hz case use
% TTC_Main(2,@(P) setfield(P,'TTC','f_c_Hz',0.5))
% The period T_c_s is recomputed from the selected frequency.

if nargin == 0, clc; end
R = [];
out = [];

RUN_MODE = 2;
if nargin >= 1 && ~isempty(mode), RUN_MODE = mode; end
assert(ismember(RUN_MODE,[1 2]),'RUN_MODE must be 1 or 2.');

P.profile = 'TTC_paper';
% Rows receive, columns send. Only F1 has direct access to L.
P.A = [0 1 0 0;
       1 0 1 0;
       1 1 0 0;
       1 0 0 0];
P.B = diag([1 0 0 0]);

P.TTC.r_c = 0.6;
P.TTC.alpha_c = 0.001*ones(1,4);
P.TTC.delta = 0.3*ones(1,4);
P.TTC.epsilon = 1e-4*ones(1,4);
P.TTC.beta1 = 5*ones(1,4);
P.TTC.beta2 = 10*ones(1,4);
P.TTC.gamma = 0.5*ones(1,4);
P.TTC.k0 = 0.1;
P.TTC.chi0 = 0.3*ones(1,4);

P.TTC.f_c_Hz = 2.8;

P.u_max = 0.2;

P.J = cat(3, ...
    diag([5.1 4.8 5.0]), ...
    diag([4.9 4.9 5.1]), ...
    diag([5.0 5.2 5.1]), ...
    diag([4.8 5.1 4.9]));

P.Delta_J = cat(3, ...
    diag([ 0.10 -0.08  0.06]), ...
    diag([-0.08  0.08  0.06]), ...
    diag([ 0.08  0.08 -0.06]), ...
    diag([-0.07  0.08  0.05]));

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
model = 'TTC';
modelFile = fullfile(root,[model '.slx']);
assert(isfile(modelFile), ...
    ['Missing model: ' model '.slx. Keep both tools, the main function and TTC.slx together.']);

if bdIsLoaded(model)
    loadedFile = get_param(model,'FileName');
    assert(strcmpi(char(string(loadedFile)),char(string(modelFile))), ...
        'Close TTC loaded from the other folder before continuing.');
else
    load_system(modelFile);
end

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
fprintf('TTC parameters saved in %s.slx.\n',model);
fprintf('d = %s\n',mat2str(P.d));
fprintf('k1 = %s\n',mat2str(P.TTC.k_1c,8));
fprintf('k2 = %s\n',mat2str(P.TTC.k_2c,8));
fprintf('alpha = %s\n',mat2str(P.TTC.alpha_c,8));
fprintf('StopTime = %.6g s, MaxStep = %.6g s\n',P.stop_time,P.max_step);

switch RUN_MODE
    case 1
        fprintf('Mode 1: Ready to run in Simulink.\n');
    case 2
        fprintf('Mode 2: Running simulation, analysis, validation, plotting and export.\n');
        [R,out] = TTC_experiment_Tools('run',P);
end
fprintf('============================================================\n\n');
end

function P = refresh_parameters_local(P)
% Recompute inertia, network weights, controller parameters and sampled initial states.
P.N = size(P.A,1);
assert(P.N==4,'TTC requires four followers F1-F4.');
assert(isequal(size(P.A),[4 4]) && isequal(size(P.B),[4 4]),'A and B must be 4 by 4.');
assert(all(diag(P.A)==0),'A must have no self-loops.');
assert(all(isfinite(P.A),'all') && all(P.A>=0,'all') && all(sum(P.A,2)>0), ...
    'Use nonnegative weights and at least one follower neighbor per follower.');
assert(isequal(P.A,[0 1 0 0;1 0 1 0;1 1 0 0;1 0 0 0]),'A must match the implemented topology.');
assert(isequal(P.B,diag(diag(P.B))),'B must be a diagonal pinning matrix.');
assert(isequal(P.B,diag([1 0 0 0])),'Only F1 has direct access to the leader.');

assert(isequal(size(P.Sigma_0),[3 4]) && isequal(size(P.Omega_0),[3 4]), ...
    'Sigma_0 and Omega_0 must be 3 by 4.');
assert(isequal(size(P.Gamma),[3 4]),'Gamma must be 3 by 4.');
for name = {'U_b0','U_ba','nu_b','phi_b','D_0_dist','D_a_dist','nu_d','phi_d'}
    assert(isequal(size(P.(name{1})),[3 4]),'%s must be 3 by 4.',name{1});
end

C = P.TTC;
validateattributes(C.f_c_Hz,{'numeric'},{'scalar','real','finite','positive'});
C.T_c_s = 1/C.f_c_Hz;
validateattributes(C.T_c_s,{'numeric'},{'scalar','real','finite','positive'});
nodeFields = {'alpha_c','delta','epsilon','beta1','beta2','gamma','chi0'};
for k = 1:numel(nodeFields)
    value = C.(nodeFields{k});
    validateattributes(value,{'numeric'},{'real','finite','nonempty'});
    if isscalar(value), value = repmat(value,1,4); end
    assert(numel(value)==4,'%s must be scalar or contain four follower values.',nodeFields{k});
    C.(nodeFields{k}) = reshape(value,1,4);
end
validateattributes(C.r_c,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(C.k0,{'numeric'},{'scalar','real','finite','positive'});
assert(all(C.alpha_c>0) && all(C.delta>0 & C.delta<=1) && all(C.epsilon>0));
assert(all(C.beta1>0) && all(C.beta2>0) && all(C.gamma>0 & C.gamma<1) && all(C.chi0>0));

P.d = sum(P.A,2).' + diag(P.B).';
assert(isequal(P.d,[2 2 2 1]),'The implemented topology requires d = [2 2 2 1].');
C.k_1c = 2*(C.gamma.*C.beta1 + C.beta2)./P.d;
C.k_2c = (C.k0+1)./(P.d.*C.delta);
P.TTC = C;
P.comparison_method = 2024;

P.J_actual = P.J + P.Delta_J;
for i = 1:4
    assert(all(eig(P.J_actual(:,:,i))>0),'F%d: actual inertia J + Delta_J must be positive definite.',i);
end
assert(all(P.Gamma(:)>0 & P.Gamma(:)<=1),'Each entry of Gamma must lie in (0,1].');
validateattributes(P.u_max,{'numeric'},{'scalar','real','finite','positive'});

[P.sigma_d,P.omega_d] = leader_reference_local(0,P);
P.comparison_hold0 = zeros(23,4);
for i = 1:4
    weights = P.A(i,:).'/sum(P.A(i,:));
    neighbor = [P.Sigma_0;P.Omega_0]*weights;
    leader = [P.sigma_d;P.omega_d]*P.B(i,i);
    P.comparison_hold0(:,i) = event_packet_local( ...
        P.Sigma_0(:,i),P.Omega_0(:,i),neighbor,leader,0,i,P);
end
end

function [sigma_d,omega_d] = leader_reference_local(t,P)
A=P.leader_amp; w=P.leader_freq; ph=P.leader_phase;
sigma_d=P.leader_offset+[A(1)*sin(w(1)*t+ph(1));A(2)*cos(w(2)*t+ph(2));A(3)*sin(w(3)*t+ph(3))];
dsigma=[A(1)*w(1)*cos(w(1)*t+ph(1));-A(2)*w(2)*sin(w(2)*t+ph(2));A(3)*w(3)*cos(w(3)*t+ph(3))];
S=[0 -sigma_d(3) sigma_d(2);sigma_d(3) 0 -sigma_d(1);-sigma_d(2) sigma_d(1) 0];
B=(1-sigma_d.'*sigma_d)*eye(3)+2*S+2*sigma_d*sigma_d.';
omega_d=4*B.'*dsigma/(1+sigma_d.'*sigma_d)^2;
end

function packet = event_packet_local(sigma_i,omega_i,neighbor,L_state,t,idx,P)
i = idx; C=P.TTC; a=sum(P.A(i,:)); b=P.B(i,i);
e_1i=a*(sigma_i-neighbor(1:3))+b*(sigma_i-L_state(1:3));
e_2i=a*(omega_i-neighbor(4:6))+b*(omega_i-L_state(4:6));
s_ck=e_2i+C.r_c*e_1i;
varphi_i=1+norm(omega_i)+norm(omega_i)^2;
u_i=-C.k_1c(i)*s_ck-C.k_2c(i)*C.alpha_c(i)*varphi_i*sign(s_ck);
packet=[sigma_i;omega_i;s_ck;t;neighbor;u_i;e_1i;0];
end
