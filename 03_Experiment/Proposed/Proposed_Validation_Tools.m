function varargout = Proposed_Validation_Tools(action,varargin)
% Proposed parameter, structure and simulation checks.
% Actions: parameters, channel, event, dynamic, tail_mean, step, structure, revision, all.
% Signals use F1-F4 in column order, with L_state as the time-varying leader.
% The model and both tool functions must be in the same folder as Proposed_Main.

if nargin < 1
    error('Specify a validation action.');
end

switch lower(string(action))
    case "parameters"
        [varargout{1},varargout{2}] = verify_parameters(varargin{:});

    case "channel"
        varargout{1} = audit_channels(varargin{:});

    case "event"
        varargout{1} = validate_event(varargin{:});

    case "dynamic"
        varargout{1} = validate_dynamic(varargin{:});

    case "tail_mean"
        varargout{1} = calculate_tail_mean_errors(varargin{:});

    case "step"
        varargout{1} = verify_step(varargin{:});

    case "structure"
        varargout{1} = verify_structure(varargin{:});

    case "revision"
        varargout{1} = verify_revision_all(varargin{:});

    case "all"
        varargout{1} = verify_all(varargin{:});

    otherwise
        error('Unknown validation action: %s',action);
end
end


function [report,proof] = verify_parameters(P)

N = P.N;
assert(isequal(N,4),'Four followers are required.');
for key = {'k1','d','D0','D','L','U','L_req','theta_s','nu_H','c_channel', ...
        'lambda0_proof','rho_lambda_ub'}
    validateattributes(P.(key{1}),{'numeric'}, ...
        {'real','positive','finite','size',[1 N]},'parameters',key{1});
end
for key = {'Gamma0','Gamma'}
    validateattributes(P.(key{1}),{'numeric'},{'real','positive','finite','size',[3 N]},'parameters',key{1});
end
for key = {'A','B'}
    validateattributes(P.(key{1}),{'numeric'},{'real','nonnegative','finite','size',[N N]},'parameters',key{1});
end
for key = {'J','Delta_J','J_actual'}
    validateattributes(P.(key{1}),{'numeric'},{'real','finite','size',[3 3 N]},'parameters',key{1});
end
for key = {'h_des','L_fraction','u_max','Theta_gain','l_H','xi','gamma_v','r','epsilon_r', ...
        'eps_H','eps_v','eta','beta1','beta2','beta3','zeta_0','kappa','delta_1', ...
        'mu_1','k_delta','epsilon_delta','epsilon_t','lambda_q','j_lower','j_upper','barPhi','bar_delta2'}
    validateattributes(P.(key{1}),{'numeric'},{'real','scalar','finite','positive'},'parameters',key{1});
end
validateattributes(P.p,{'numeric'},{'integer','positive','finite','scalar'},'parameters','p');
validateattributes(P.s0,{'numeric'},{'real','finite','size',[3 N]},'parameters','s0');
validateattributes(P.vhat0,{'numeric'},{'real','finite','scalar','nonnegative'},'parameters','vhat0');
validateattributes(P.c_delta,{'numeric'},{'real','finite','scalar','nonnegative'},'parameters','c_delta');
assert(P.beta1>P.beta3,'The dynamic threshold requires beta1 > beta3 > 0.');
assert(all(P.theta_s<1 & P.nu_H<1),'theta_s and nu_H must lie in (0,1).');
assert(P.m==1+6*P.p && isequal(P.Hhat0,zeros(3*P.m,1)), ...
    'Refresh the basis size and zero initial weights.');

t = P.theta_s;
nu = P.nu_H;
c = P.c_channel;
w = P.lambda0_proof;
rho = P.rho_lambda_ub;
Bz = P.eta*P.beta2/2;
E = P.bar_delta2*P.delta_1;

d = sum(P.A,2).' + diag(P.B).';
D0 = (d.*min(P.Gamma0,[],1))*P.h_des;
D = (d.*min(P.Gamma,[],1))*P.h_des;
L = P.L_fraction*D0;
U = 1.05*(d.*max(P.Gamma0,[],1));
expected = [d; D0; D; L; U; max(L,c.*D); max(abs(w-L),abs(w-U))];
stored = [P.d; P.D0; P.D; P.L; P.U; P.L_req; rho];
proof.Derived = all(abs(stored-expected)<=4*eps(expected),1) ...
    & P.barPhi==sqrt(P.m) & P.bar_delta2==1+P.c_delta;
proof.Bounds = P.L<=P.L_req & P.L_req<=P.U & d.*min(P.Gamma,[],1)>=P.L_req;
proof.Inertia = false(1,N);
for i = 1:N
    J = P.J_actual(:,:,i);
    ev = eig((J+J.')/2);
    proof.Inertia(i) = isequal(J,P.J(:,:,i)+P.Delta_J(:,:,i)) && issymmetric(J) ...
        && all(ev>0 & ev>=P.j_lower & ev<=P.j_upper);
end
proof.Prerequisites = proof.Derived & proof.Bounds & proof.Inertia;
proof.Applicable = P.event_enabled==1 && P.nn_enabled==1 && P.p==2;

ce = P.k1.*P.U./(4*t);
as = (1-t).*P.k1.*P.L - P.eps_H/2 - Bz*E*(1+P.eps_v);
ae = Bz*(1-E*(1+1/P.eps_v)) - ce;
aH = (1-nu).*P.l_H.*w - rho.^2.*P.barPhi^2/(2*P.eps_H);
av = c.*P.gamma_v/2;
azeta = repmat(P.eta*(P.beta1-P.beta3)/2,1,N);
coeff = [as;ae;aH;av;azeta];
positive = all(isfinite(coeff) & coeff>0,1).';

proof.alpha = min([2*as/P.j_upper; 2*aH.*P.Theta_gain./w; ...
    2*P.xi*av./c; 2*azeta/P.eta],[],1);
Rbeta = 1 + P.beta2/(P.beta1-P.beta3);
varpi = sqrt(Rbeta*E);
proof.g_snapshot = P.barPhi^2*(1+varpi)./(P.k1*P.l_H);
proof.Snapshot = isfinite(proof.g_snapshot) & proof.g_snapshot<1;
proof.Bz = Bz;
proof.E = E;
proof.L_req = P.L_req;

report = table(ce.',as.',ae.',aH.',av.',azeta.',positive, ...
    'VariableNames',{'c_e','a_s','a_e','a_H','a_v','a_zeta','Positive'}, ...
    'RowNames',cellstr(compose('F%d',1:size(P.A,1))));

proof.u0 = zeros(3,N);
proof.Initial = false(1,N);
for i = 1:N
    s_i = P.s0(:,i);
    u0 = -P.k1(i)*s_i - P.vhat0^2*s_i/(P.D(i)*(P.vhat0*norm(s_i)+P.epsilon_r));
    proof.u0(:,i) = u0;
    h0 = ones(3,1);
    mask = abs(u0)>=P.u_max;
    h0(mask) = P.u_max./abs(u0(mask));
    lambda0 = P.d(i)*P.Gamma(:,i).*h0;
    usat0 = min(max(u0,-P.u_max),P.u_max);
    audit = channel_one(P,i,0,u0.',usat0.',h0.',lambda0.');
    proof.Initial(i) = audit.Passed;
    proof.h0(:,i) = h0;
    proof.lambda0(:,i) = lambda0;
    proof.hNeed(:,i) = P.L_req(i)./(P.d(i)*P.Gamma(:,i));
end
proof.Passed = proof.Applicable && all(proof.Prerequisites & proof.Initial ...
    & positive.' & proof.Snapshot & isfinite(proof.alpha) & proof.alpha>0);
end


function report = audit_channels(out,P,proof)
rows = cell(P.N,1);
for i = 1:P.N
    prefix = sprintf('F%d_',i);
    [t,u_i] = get_signal_local(out,[prefix 'u']);
    [ts,u_sat_i] = get_signal_local(out,[prefix 'u_sat']);
    [th,h] = get_signal_local(out,[prefix 'h']);
    [tl,lambda] = get_signal_local(out,[prefix 'lambda']);
    assert(isequal(t,ts,th,tl) && ~isempty(t) && t(1)==0 && abs(t(end)-P.stop_time)<=1e-10, ...
        'F%d: inconsistent channel times or incomplete coverage of [0, %.17g].',i,P.stop_time);
    a = channel_one(P,i,t,u_i,u_sat_i,h,lambda);
    a.InitialOK = max(abs(u_i(1,:).'-proof.u0(:,i)))<=1e-10 ...
        && max(abs(h(1,:).'-proof.h0(:,i)))<=1e-10 ...
        && max(abs(lambda(1,:).'-proof.lambda0(:,i)))<=1e-10;
    if ~a.InitialOK
        [~,j] = max(abs(u_i(1,:).'-proof.u0(:,i)));
        warning('F%d, axis %d, t=0: command %.17g, expected %.17g, minimum lower margin %.10g.', ...
            i,j,u_i(1,j),proof.u0(j,i),a.MarginLow);
    end
    a.Passed = a.Passed && a.InitialOK;
    rows{i} = a;
end
report = vertcat(rows{:});
report.Properties.RowNames = cellstr(compose('F%d',1:P.N));
end


function a = channel_one(P,i,t,u_i,u_sat_i,h,lambda)
assert(iscolumn(t) && ~isempty(t) && all(isfinite(t)) && all(diff(t)>=0), ...
    'F%d: invalid channel time stamps.',i);
data = {u_i,u_sat_i,h,lambda};
labels = {'u','usat','h','lambda'};
for k = 1:numel(data)
    x = data{k};
    assert(isreal(x) && isequal(size(x),[numel(t) 3]),'F%d: %s must be a real matrix with three columns and one row per time stamp.',i,labels{k});
    [r,j] = find(~isfinite(x),1);
    if ~isempty(r)
        error('F%d, axis %d, t=%.17g: %s = %.17g. A finite value is required to compute the margin.',i,j,t(r),labels{k},x(r,j));
    end
end
tol = 1e-10;
gainAxis = P.d(i)*P.Gamma(:,i).';
hRef = ones(size(u_i));
mask = abs(u_i)>=P.u_max;
hRef(mask) = P.u_max./abs(u_i(mask));
usatRef = min(max(u_i,-P.u_max),P.u_max);
lambdaRef = hRef.*gainAxis;
hNeed = P.L_req(i)./gainAxis;
satOK = all(abs(u_sat_i)<=P.u_max+tol & abs(u_sat_i-usatRef)<=tol,'all');
ratioOK = all(h>0 & h<=1+tol & abs(h-hRef)<=tol & h>=hNeed-tol,'all');
lambdaOK = all(abs(lambda-lambdaRef)<=tol & lambda>=P.L(i)-tol ...
    & lambda>=P.c_channel(i)*P.D(i)-tol & lambda<=P.U(i)+tol,'all');
low = min(lambda,[],'all');
high = max(lambda,[],'all');
passed = satOK && ratioOK && lambdaOK;
a = table(satOK,ratioOK,lambdaOK,low/P.D(i),low-P.L_req(i),P.U(i)-high,passed, ...
    'VariableNames',{'SatOK','RatioOK','LambdaOK','MinLambdaOverD','MarginLow','MarginHigh','Passed'});
if ~passed
    bad = abs(u_sat_i)>P.u_max+tol | abs(u_sat_i-usatRef)>tol | h<=0 | h>1+tol ...
        | abs(h-hRef)>tol | h<hNeed-tol | abs(lambda-lambdaRef)>tol ...
        | lambda<P.L(i)-tol | lambda<P.c_channel(i)*P.D(i)-tol | lambda>P.U(i)+tol;
    [r,j] = find(bad,1);
    warning(['F%d, axis %d, t=%.17g: measured [u_sat h lambda]=%s, expected %s, minimum h %.12g, ' ...
        'lambda must lie in [%.12g, %.12g], minimum margins %.12g / %.12g.'], ...
        i,j,t(r),mat2str([u_sat_i(r,j) h(r,j) lambda(r,j)],15), ...
        mat2str([usatRef(r,j) hRef(r,j) lambdaRef(r,j)],15),hNeed(j),P.L_req(i),P.U(i),a.MarginHigh,a.MarginLow);
end
end


function report = validate_event(out,P)

N = size(P.A,1);
values = zeros(N,11);

for i = 1:N
    prefix = sprintf('F%d_',i);

    [t,held] = get_signal_local(out,[prefix 'held']);
    [~,sigma_i] = get_signal_local(out,[prefix 'sigma']);
    [~,omega_i] = get_signal_local(out,[prefix 'omega']);
    [~,s_i] = get_signal_local(out,[prefix 'event_s']);
    [~,current_s] = get_signal_local(out,[prefix 's']);
    [~,sk_state] = get_signal_local(out,[prefix 'sampled_s_state']);
    [~,snapshot] = get_signal_local(out,[prefix 'neighbor_snapshot']);
    [~,latest] = get_signal_local(out,[prefix 'latest_neighbor']);
    [~,e_si] = get_signal_local(out,[prefix 'e_s']);
    [~,delta_2] = get_signal_local(out,[prefix 'delta_2']);
    [~,Delta] = get_signal_local(out,[prefix 'Delta']);
    formula_error = max(abs(e_si-(current_s-sk_state)),[],'all');
    expected = sum(e_si.^2,2)-delta_2.*(P.delta_1*sum(sk_state.^2,2)+P.epsilon_t);
    formula_error = max(formula_error,max(abs(Delta-expected)));
    snapshot_reset_error = 0;
    post_reset_error = 0;
    snapshot_violation = 0;
    if P.event_enabled
        jumps = find(max(abs(diff(snapshot)),[],2)>1e-10)+1;
        events = held(find(diff(held(:,10))>0)+1,10);
        for k = jumps.'
            if isempty(events) || min(abs(events-t(k)))>1e-9
                snapshot_violation = snapshot_violation+1;
            end
        end
    end
    [~,pulse] = get_signal_local(out,[prefix 'event_pulse']);

    changed = find(diff(held(:,10))>0)+1;

    data_changes = max(abs(diff(held(:,[1:9 11:16]))),[],2)>1e-10;
    time_changes = diff(held(:,10))>0;
    hold_violation = sum(data_changes & ~time_changes);

    if isempty(changed)
        reset_error = 0;
        time_error = 0;
        pulse_mismatch = 0;
    else
        reset_error = max(abs(held(changed,1:9) ...
            - [sigma_i(changed,:) omega_i(changed,:) s_i(changed,:)]),[],'all');

        time_error = max(abs(held(changed,10)-t(changed)));
        snapshot_reset_error = max(abs(held(changed,11:16)-latest(changed,:)),[],'all');
        L_state = Proposed_experiment_Tools('get_leader',out,t(changed));
        a = sum(P.A(i,:)); b = P.B(i,i);
        x = held(changed,1:3); w = held(changed,4:6); nb = held(changed,11:16);
        expected_s = a*(w-nb(:,4:6)+P.r*(x-nb(:,1:3))) ...
            + b*(w-L_state(:,4:6)+P.r*(x-L_state(:,1:3)));
        post_reset_error = max(abs(expected_s-held(changed,7:9)),[],'all');

        pulse_mismatch = 0;
        for k = changed.'
            same_time = abs(t-t(k))<1e-9;
            pulse_mismatch = pulse_mismatch + ~any(pulse(same_time)>0);
        end
    end

    event_times = held(changed,10);
    active = t(pulse>0);
    stray = 0;

    for k = 1:numel(active)
        if isempty(event_times) || min(abs(active(k)-event_times))>1e-9
            stray = stray+1;
        end
    end

    passed = hold_violation==0 ...
        && reset_error<1e-6 ...
        && time_error<1e-9 ...
        && pulse_mismatch==0 ...
        && stray==0 && snapshot_violation==0 ...
        && snapshot_reset_error<1e-8 && post_reset_error<1e-8 && formula_error<1e-10;

    values(i,:) = [numel(changed),reset_error,time_error, ...
        hold_violation,pulse_mismatch,stray,passed, ...
        snapshot_reset_error,snapshot_violation,post_reset_error,formula_error];
end

report = array2table(values, ...
    'VariableNames',{'EventCount','MaxResetError','MaxEventTimeError', ...
    'OffEventChanges','MissingPulse','StrayPulseSamples','Passed', ...
    'MaxSnapshotResetError','OffEventSnapshotChanges','MaxPostResetError','MaxTriggerFormulaError'}, ...
    'RowNames',cellstr(compose('F%d',1:N)));
end


function report = validate_dynamic(out,P,destination)

if nargin < 3 || isempty(destination)
    destination = fullfile(fileparts(mfilename('fullpath')),'results','validation');
end
if ~exist(destination,'dir')
    mkdir(destination);
end

N = size(P.A,1);
values = zeros(N,9);

for i = 1:N
    prefix = sprintf('F%d_',i);

    [t,u_b_i] = get_signal_local(out,[prefix 'u_b']);
    [~,rho_i] = get_signal_local(out,[prefix 'rho']);

    expected_bias = P.U_b0(:,i).' ...
        + P.U_ba(:,i).'.*sin(t*P.nu_b(:,i).' + P.phi_b(:,i).');

    expected_dist = P.D_0_dist(:,i).' ...
        + P.D_a_dist(:,i).'.*sin( ...
        t*P.nu_d(:,i).' + P.phi_d(:,i).');

    bias_error = max(abs(u_b_i-expected_bias),[],'all');
    dist_error = max(abs(rho_i-expected_dist),[],'all');

    bias_span = min(max(u_b_i,[],1)-min(u_b_i,[],1));
    dist_span = min(max(rho_i,[],1)-min(rho_i,[],1));

    [tu,u_i] = get_signal_local(out,[prefix 'u']);
    [~,h] = get_signal_local(out,[prefix 'h']);

    [tu,iu] = unique(tu,'last');
    u_i = u_i(iu,:);
    h = h(iu,:);
    dt = diff(tu);

    saturated = any(abs(u_i(1:end-1,:))>=P.u_max,2);
    below = any(h(1:end-1,:)<P.h_des,2);
    duration = max(tu(end)-tu(1),eps);

    [~,held] = get_signal_local(out,[prefix 'held']);
    times = unique(held(held(:,10)>0,10));
    intervals = diff([0;times]);

    peak = 0;
    left = 1;
    for right = 1:numel(times)
        while times(right)-times(left)>1
            left = left+1;
        end
        peak = max(peak,right-left+1);
    end

    passed = bias_error<1e-12 ...
        && dist_error<1e-12 ...
        && bias_span>0 ...
        && dist_span>0;

    values(i,:) = [ ...
        bias_error,dist_error,bias_span,dist_span, ...
        sum(dt.*saturated)/duration, ...
        sum(dt.*below)/duration, ...
        sum(intervals<1e-3), ...
        peak, ...
        passed];
end

report = array2table(values, ...
    'VariableNames',{'BiasFormulaError','DisturbanceFormulaError', ...
    'MinAxisBiasRange','MinAxisDisturbanceRange','SaturatedTimeFraction', ...
    'BelowHTimeFraction','IntervalsBelow1ms','PeakEventsIn1s','Passed'}, ...
    'RowNames',cellstr(compose('F%d',1:N)));

writetable(report,fullfile(destination, ...
    'dynamic_inputs_and_event_density.csv'),'WriteRowNames',true);
end


function report = calculate_tail_mean_errors(out,P)

if ~isfield(P,'mean_recorded_length')
    error(['Missing mean_recorded_length in P. Set it in ', ...
        'the solver settings in Proposed_Main.m.']);
end

validateattributes(P.mean_recorded_length,{'numeric'}, ...
    {'scalar','real','finite','positive','<=',P.stop_time}, ...
    mfilename,'P.mean_recorded_length');

N = size(P.A,1);
values = zeros(N,2);

for i = 1:N
    prefix = sprintf('F%d_',i);

    [t,sigma_i] = get_signal_local(out,[prefix 'sigma']);
    [t_omega,omega_i] = get_signal_local(out,[prefix 'omega']);

    if numel(t_omega) ~= numel(t) || ...
            max(abs(t_omega(:)-t(:))) > 1e-12

        [t_omega_unique,idx_omega] = unique(t_omega,'last');
        omega_unique = omega_i(idx_omega,:);

        omega_i = interp1(t_omega_unique,omega_unique,t,'linear');
    end

    L_state = Proposed_experiment_Tools('get_leader',out,t);

    sigma_error = sigma_i - L_state(:,1:3);
    omega_error = omega_i - L_state(:,4:6);

    [t_unique,idx] = unique(t,'last');
    sigma_error = sigma_error(idx,:);
    omega_error = omega_error(idx,:);

    t_end = t_unique(end);
    t_start = max(t_unique(1), ...
        t_end - P.mean_recorded_length);

    sigma_start = interp1(t_unique,sigma_error,t_start,'linear');
    omega_start = interp1(t_unique,omega_error,t_start,'linear');

    tail_index = t_unique > t_start;

    t_tail = [t_start; t_unique(tail_index)];
    sigma_tail = [sigma_start; sigma_error(tail_index,:)];
    omega_tail = [omega_start; omega_error(tail_index,:)];

    duration = t_tail(end) - t_tail(1);

    if duration <= eps
        mean_sigma_axis = abs(sigma_tail(end,:));
        mean_omega_axis = abs(omega_tail(end,:));
    else
        mean_sigma_axis = ...
            trapz(t_tail,abs(sigma_tail),1) / duration;

        mean_omega_axis = ...
            trapz(t_tail,abs(omega_tail),1) / duration;
    end

    values(i,1) = mean(mean_sigma_axis);
    values(i,2) = mean(mean_omega_axis);
end

report = array2table(values, ...
    'VariableNames',{'MeanAbsMRPError','MeanAbsOmegaError'}, ...
    'RowNames',cellstr(compose('F%d',1:N)));
end


function comparison = verify_step(P)

root = fileparts(mfilename('fullpath'));
model = 'Proposed';
load_system(fullfile(root,[model '.slx']));

mw = get_param(model,'ModelWorkspace');
originalP = getVariable(mw,'P');
settings = {'StopTime','MaxStep','RelTol','AbsTol','Dirty'};
valuesBefore = cellfun(@(name)get_param(model,name),settings,'UniformOutput',false);
restore = onCleanup(@() restore_model(model,mw,originalP,settings,valuesBefore));

assignin(mw,'P',P);
apply_solver(model,P);
fprintf('Step-size check: baseline MaxStep = %.6g s ...\n',P.max_step);
reference = sim(model);

Q = P;
Q.max_step = P.max_step/2;
assignin(mw,'P',Q);
apply_solver(model,Q);
fprintf('Step-size check: refined MaxStep = %.6g s ...\n',Q.max_step);
refined = sim(model);

grid = (0:0.01:P.stop_time).';
values = zeros(size(P.A,1),5);

for i = 1:size(P.A,1)
    [ta,xa] = get_signal_local(reference,sprintf('F%d_sigma',i));
    [tb,xb] = get_signal_local(refined,sprintf('F%d_sigma',i));
    [ta,ia] = unique(ta,'last');
    [tb,ib] = unique(tb,'last');

    max_sigma = max(abs( ...
        interp1(ta,xa(ia,:),grid) - interp1(tb,xb(ib,:),grid)),[],'all');

    [ta,xa] = get_signal_local(reference,sprintf('F%d_omega',i));
    [tb,xb] = get_signal_local(refined,sprintf('F%d_omega',i));
    [ta,ia] = unique(ta,'last');
    [tb,ib] = unique(tb,'last');

    max_omega = max(abs( ...
        interp1(ta,xa(ia,:),grid) - interp1(tb,xb(ib,:),grid)),[],'all');

    [~,a] = get_signal_local(reference,sprintf('F%d_held',i));
    [~,b] = get_signal_local(refined,sprintf('F%d_held',i));

    ea = unique(a(a(:,10)>0,10));
    eb = unique(b(b(:,10)>0,10));

    if isempty(ea) && isempty(eb)
        dt = 0;
    elseif numel(ea)==numel(eb)
        dt = max(abs(ea-eb),[],'all');
    else
        dt = NaN;
    end

    values(i,:) = [max_sigma,max_omega,numel(ea),numel(eb),dt];
end

comparison = array2table(values, ...
    'VariableNames',{'MaxAttitudeComponentDifference', ...
    'MaxOmegaComponentDifference','ReferenceEventCount', ...
    'RefinedEventCount','MaxPairedEventTimeDifference_s'}, ...
    'RowNames',cellstr(compose('F%d',1:size(P.A,1))));

destination = fullfile(root,'results','refinement');
if ~exist(destination,'dir')
    mkdir(destination);
end

writetable(comparison,fullfile(destination,'step_comparison.csv'), ...
    'WriteRowNames',true);

disp(comparison);
end


function report = verify_structure(P)

root = fileparts(mfilename('fullpath'));
model = 'Proposed';
load_system(fullfile(root,[model '.slx']));

N = size(P.A,1);
assert(N==4,'The structural check requires four followers.');

for i = 1:N
    sc = sprintf('%s/F%d',model,i);
    assert(getSimulinkBlockHandle(sc)>0,'Missing %s.',sc);
end

assert(isequal(P.A,[0 1 0 0;1 0 1 0;1 1 0 0;1 0 0 0]));
assert(isequal(P.B,diag([1 0 0 0])));
for i = 1:N
    sc = sprintf('%s/F%d',model,i);
    if P.B(i,i)>0
        source_is(sc,1,[model '/Leader_Reference'],1);
    else
        zero = sprintf('%s/No_Leader_F%d',model,i);
        source_is(sc,1,zero,1);
        assert(strcmp(get_param(zero,'Value'),'zeros(6,1)'));
    end
end

for i = 1:N
    sc = sprintf('%s/F%d',model,i);

    assert(str2double(get_param([sc '/Index'],'Value'))==i, ...
        'Incorrect Index in %s.',sc);

    if P.B(i,i)>0
        source_is(sc,1,[model '/Leader_Reference'],1);
    end

    source_is([sc '/Spacecraft_Dynamics'],2,[sc '/Environment_Inputs'],1);
    source_is([sc '/Spacecraft_Dynamics'],3,[sc '/Environment_Inputs'],2);

    holdBlock = [sc '/Event_Sample_Hold/Atomic_Hold'];
    assert(strcmp(get_param(holdBlock,'ExternalReset'),'level hold'));
    trigger = [sc '/Dynamic_Event_Trigger'];
    assert(strcmp(get_param([trigger '/Trigger_Nonnegative'],'relop'),'>='));
    source_is([trigger '/Trigger_Nonnegative'],1,[trigger '/Zeta_And_Filter_Dynamics'],3);
    source_is([trigger '/Event'],1,[trigger '/Trigger_Nonnegative'],1);
    source_is([trigger '/Zeta_And_Filter_Dynamics'],3,[trigger '/Zeta'],1);
    source_is([trigger '/Zeta'],1,[trigger '/Zeta_And_Filter_Dynamics'],2);
    assert(strcmp(get_param(holdBlock,'ShowStatePort'),'on'));
    assert(strcmp(get_param([sc '/Event_Sample_Hold/Zero_Derivative'],'Value'),'zeros(16,1)'));

    hp = get_param(holdBlock,'PortHandles');
    up = get_param([sc '/Event_Sample_Hold/Unpack_State'],'PortHandles');
    line = get_param(up.Inport(1),'Line');
    assert(line~=-1 && get_param(line,'SrcPortHandle')==hp.State, ...
        'Unpack_State in %s must use the Atomic_Hold state port.',sc);

    source_is([sc '/Event_Sample_Hold/Unpack_Output'],1,holdBlock,1);
    source_is([sc '/Controller'],1,[sc '/Composite_Error'],1);
    rt = sfroot;
    chart = rt.find('-isa','Stateflow.EMChart','Path',[sc '/Controller']);
    assert(isscalar(chart) && contains(chart.Script,'function u_i = consensus_controller(') ...
        && count(chart.Script,'u_ri = -v_hat_i^2*s_i/(P.D(i)*(v_hat_i*norm(s_i)+P.epsilon_r));')==1 ...
        && ~contains(chart.Script,'P.lambda_lower'),'Incorrect robust denominator in %s.',sc);
    source_is([sc '/Controller'],2,[sc '/Event_Sample_Hold'],3);
    source_is([sc '/Dynamic_Event_Trigger'],4,[sc '/Event_Sample_Hold'],2);
end

for i = 1:N
    average = sprintf('%s/F%d_Neighbor_Average',model,i);
    neighbors = find(P.A(i,:)~=0);
    ports = get_param(average,'PortHandles');
    assert(numel(ports.Inport)==numel(neighbors) && isscalar(ports.Outport));
    source_is(sprintf('%s/F%d',model,i),2,average,1);
    for k = 1:numel(neighbors)
        j = neighbors(k);
        source_is(average,k,sprintf('%s/F%d',model,j),1);
        input = sprintf('%s/From_F%d',average,j);
        gain = sprintf('%s/Weight_F%d',average,j);
        assert(str2double(get_param(input,'Port'))==k);
        assert(strcmp(get_param(gain,'BlockType'),'Gain'));
        assert(strcmp(get_param(gain,'Gain'),sprintf('P.A(%d,%d)/sum(P.A(%d,:))',i,j,i)));
        source_is(gain,1,input,1);
        source_is([average '/Weighted_Sum'],k,gain,1);
    end
    assert(strcmp(get_param([average '/Weighted_Sum'],'Inputs'),repmat('+',1,max(2,numel(neighbors)))));
    if isscalar(neighbors)
        source_is([average '/Weighted_Sum'],2,[average '/Zero_Vector'],1);
        assert(strcmp(get_param([average '/Zero_Vector'],'Value'),'zeros(6,1)'));
    end
    source_is([average '/Neighbor_Average'],1,[average '/Weighted_Sum'],1);
    source_is([sprintf('%s/F%d',model,i) '/Error_Calculation'],3, ...
        [sprintf('%s/F%d',model,i) '/Neighbor_Snapshot'],1);
    sc = sprintf('%s/F%d',model,i);
    source_is([sc '/Neighbor_Snapshot'],1,[sc '/Event_Sample_Hold'],5);
    source_is([sc '/Event_Error_Calculation'],3,[sc '/Neighbor_Broadcast'],1);
    source_is([sc '/Event_Sample_Hold'],3,[sc '/Event_Composite_Error'],1);
    source_is([sc '/Event_Sample_Hold'],5,[sc '/Neighbor_Broadcast'],1);
    hp = get_param([sc '/Event_Sample_Hold/Atomic_Hold'],'PortHandles');
    np = get_param([sc '/Event_Sample_Hold/Unpack_Neighbor_State'],'PortHandles');
    line = get_param(np.Inport(1),'Line');
    assert(get_param(line,'SrcPortHandle')==hp.State);
end
assert(isempty(find_system(model,'SearchDepth',1,'Name','F1_F2_Communication')));
assert(isempty(find_system(model,'SearchDepth',1,'Name','F3_F4_Communication')));

source_is([model '/Leader_Reference/Leader_Trajectory'],1, ...
    [model '/Leader_Reference/Clock'],1);

assert(isempty(find_system(model,'SearchDepth',1,'Name','No_Neighbor')));

assert(str2double(get_param([model '/Attitude_Scope'],'NumInputPorts'))==N);
assert(str2double(get_param([model '/Angular_Velocity_Scope'],'NumInputPorts'))==N);

report = struct( ...
    'Followers',N, ...
    'TopologyPassed',true, ...
    'EventHoldPassed',true, ...
    'DynamicLeaderPassed',true, ...
    'Passed',true);

fprintf('Key Simulink structure checks passed.\n');
end


function result = verify_revision_all(P)

root = fileparts(mfilename('fullpath'));
model = 'Proposed';
load_system(fullfile(root,[model '.slx']));

structure = verify_structure(P);
offline = verify_parameters(P);

mw = get_param(model,'ModelWorkspace');
originalP = getVariable(mw,'P');
settings = {'StopTime','MaxStep','RelTol','AbsTol','Dirty'};
valuesBefore = cellfun(@(name)get_param(model,name),settings,'UniformOutput',false);
restore = onCleanup(@() restore_model(model,mw,originalP,settings,valuesBefore));

rows = zeros(4,6);

for order = 1:4
    Q = P;
    Q.p = order;
    Q.m = 1 + 6*Q.p;
    Q.barPhi = sqrt(Q.m);
    Q.Hhat0 = zeros(3*Q.m,1);
    Q.stop_time = 2;

    assignin(mw,'P',Q);
    apply_solver(model,Q);

    set_param(model,'SimulationCommand','update');

    out = sim(model);
    integrity = validate_event(out,Q);
    theory = verify_parameters(Q);

    dimPassed = true;
    for i = 1:size(Q.A,1)
        [~,Phi_i] = get_signal_local(out,sprintf('F%d_Phi',i));
        [~,H] = get_signal_local(out,sprintf('F%d_H_hat_vec',i));

        dimPassed = dimPassed ...
            && size(Phi_i,2)==Q.m ...
            && size(H,2)==3*Q.m ...
            && all(isfinite(H),'all');
    end

    rows(order,:) = [ ...
        order, ...
        Q.m, ...
        3*Q.m, ...
        dimPassed, ...
        all(integrity.Passed), ...
        all(theory.Positive)];

    fprintf('p=%d: compilation and 2 s simulation completed, m=%d, positivity=%d\n', ...
        order,Q.m,all(theory.Positive));
end

orders = array2table(rows, ...
    'VariableNames',{'Order','BasisDimension','WeightDimension', ...
    'DimensionAndRunPassed','EventHoldPassed','OfflinePositive'});

destination = fullfile(root,'results','revision');
if ~exist(destination,'dir')
    mkdir(destination);
end

writetable(orders,fullfile(destination,'order_checks.csv'));

result = struct;
result.structure = structure;
result.offline = offline;
result.orders = orders;
result.passed = structure.Passed ...
    && all(orders.DimensionAndRunPassed) ...
    && all(orders.EventHoldPassed);

disp(orders);
end


function report = verify_all(out,P,destination)

if nargin < 3 || isempty(destination)
    destination = fullfile(fileparts(mfilename('fullpath')),'results','validation');
end

report = struct;
[report.parameters,report.proof] = verify_parameters(P);
report.channel = audit_channels(out,P,report.proof);
report.event = validate_event(out,P);
report.dynamic = validate_dynamic(out,P,destination);
report.structure = verify_structure(P);

report.passed = all(report.parameters.Positive) && report.proof.Passed ...
    && all(report.channel.Passed) ...
    && all(report.event.Passed) ...
    && all(report.dynamic.Passed) ...
    && report.structure.Passed;
end


function [t,data] = get_signal_local(out,name)
element = out.logsout.getElement(name);
if isempty(element)
    error('Missing logsout signal: %s',name);
end

ts = element.Values;
t = ts.Time(:);

if ts.IsTimeFirst
    data = reshape(ts.Data,numel(t),[]);
else
    data = reshape(ts.Data,[],numel(t)).';
end
end


function source_is(destination,port,source,source_port)
dst = get_param(destination,'PortHandles');
src = get_param(source,'PortHandles');

line = get_param(dst.Inport(port),'Line');

assert(line~=-1 && get_param(line,'SrcPortHandle')==src.Outport(source_port), ...
    'Unexpected connection at %s, input port %d.',destination,port);
end


function apply_solver(model,P)
set_param(model, ...
    'StopTime',num2str(P.stop_time,17), ...
    'MaxStep',num2str(P.max_step,17), ...
    'RelTol',num2str(P.rel_tol,17), ...
    'AbsTol',num2str(P.abs_tol,17));
end


function restore_model(model,mw,P,settings,valuesBefore)
assignin(mw,'P',P);
for k = 1:numel(settings)
    set_param(model,settings{k},valuesBefore{k});
end
end
