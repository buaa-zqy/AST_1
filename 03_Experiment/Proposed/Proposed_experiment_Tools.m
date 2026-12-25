function varargout = Proposed_experiment_Tools(action,varargin)
% Proposed simulation, analysis and export.
% Actions: run, analyze, plot, get_signal, get_leader, tune_k1, export_previews.
% Signals use F1-F4 in column order, with L_state as the time-varying leader.
% The model and both tool functions must be in the same folder as Proposed_Main.

if nargin < 1
    error('Specify an action, e.g. Proposed_experiment_Tools(''run'',P).');
end

switch lower(string(action))
    case "run"
        varargout{1} = run_experiment(varargin{:});

    case "analyze"
        varargout{1} = analyze_results(varargin{:});

    case "plot"
        plot_results(varargin{:});

    case "get_signal"
        [varargout{1},varargout{2}] = get_signal(varargin{:});

    case "get_leader"
        varargout{1} = get_leader_at_time(varargin{:});

    case "tune_k1"
        varargout{1} = tune_k1(varargin{:});

    case "export_previews"
        export_previews(varargin{:});

    otherwise
        error('Unknown action: %s',action);
end
end


function result = run_experiment(P)

root = fileparts(mfilename('fullpath'));
model = 'Proposed';
modelFile = fullfile(root,[model '.slx']);

if ~isfile(modelFile)
    error('Cannot find %s. Keep the model and this tool together.',modelFile);
end

if ~bdIsLoaded(model)
    load_system(modelFile);
end
assert(strcmpi(get_param(model,'FileName'),modelFile),'Close the duplicate model loaded from another directory.');

mw = get_param(model,'ModelWorkspace');
assignin(mw,'P',P);

set_param(model, ...
    'StopTime',num2str(P.stop_time,17), ...
    'MaxStep',num2str(P.max_step,17), ...
    'RelTol',num2str(P.rel_tol,17), ...
    'AbsTol',num2str(P.abs_tol,17));

runStamp = char(datetime('now','Format','yyyyMMdd_HHmmss'));
runName = sprintf('%s_%s',P.profile,runStamp);
destination = fullfile(root,'results',runName);

suffix = 1;
while exist(destination,'dir')
    runName = sprintf('%s_%s_%02d',P.profile,runStamp,suffix);
    destination = fullfile(root,'results',runName);
    suffix = suffix + 1;
end

mkdir(destination);

P.experiment_name = runName;
P.experiment_time = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));

fprintf('\nUpdating and simulating the model for %.3f s ...\n',P.stop_time);
set_param(model,'SimulationCommand','update');

tic;
out = sim(model);
elapsed = toc;

result = analyze_results(out,P,destination);
result.elapsed_seconds = elapsed;

plot_results(out,P,destination);

fprintf('Experiment completed in %.2f s.\n',elapsed);
fprintf('Experiment folder: %s\n',runName);
fprintf('Results: %s\n',destination);
disp(result.metrics);

if result.all_pass
    fprintf('All finite-horizon checks passed.\n');
else
    warning('At least one numerical check failed. See checks.csv and Validation_Report.md.');
end
end


function result = analyze_results(out,P,destination)

if ~exist(destination,'dir')
    mkdir(destination);
end

attitude_tolerance = 0.01;
omega_tolerance = 0.01;
N = size(P.A,1);

metrics = zeros(N,15);
checks = false(N,10);
event_times = cell(N,1);
[result.offline,result.proof] = Proposed_Validation_Tools('parameters',P);
result.channel = Proposed_Validation_Tools('channel',out,P,result.proof);

for i = 1:N
    prefix = sprintf('F%d_',i);

    [t,sigma_i] = get_signal(out,[prefix 'sigma']);
    [~,omega_i] = get_signal(out,[prefix 'omega']);
    [~,u_i] = get_signal(out,[prefix 'u']);
    [~,h] = get_signal(out,[prefix 'h']);
    [~,lambda] = get_signal(out,[prefix 'lambda']);
    [~,hnorm] = get_signal(out,[prefix 'Hnorm']);
    [~,v_hat_i] = get_signal(out,[prefix 'v_hat']);
    [~,zeta_i] = get_signal(out,[prefix 'zeta']);
    [~,delta_2] = get_signal(out,[prefix 'delta_2']);
    [~,s_i] = get_signal(out,[prefix 's']);
    [~,Phi_i] = get_signal(out,[prefix 'Phi']);
    [~,held] = get_signal(out,[prefix 'held']);

    event_times{i} = unique(held(held(:,10)>0,10));
    intervals = diff([0;event_times{i}]);

    if isempty(intervals)
        min_interval = NaN;
        mean_interval = NaN;
    else
        min_interval = min(intervals);
        mean_interval = mean(intervals);
    end

    L_state = get_leader_at_time(out,t);
    att = vecnorm(sigma_i-L_state(:,1:3),2,2);
    ang = vecnorm(omega_i-L_state(:,4:6),2,2);

    tail = t >= max(0,P.stop_time-10);

    finite = true;
    names = {'sigma','omega','u','u_sat','h','lambda','H_hat_vec','v_hat','zeta', ...
        'delta_2','s','e_s','q','Delta','Delta_dot_est','held','u_b','rho'};
    for j = 1:numel(names)
        [~,data] = get_signal(out,[prefix names{j}]);
        finite = finite && all(isfinite(data),'all');
    end

    checks(i,:) = [ ...
        finite, ...
        result.channel.SatOK(i), ...
        result.channel.RatioOK(i), ...
        result.channel.LambdaOK(i), ...
        min(zeta_i) >= -1e-8, ...
        all(delta_2>1 & delta_2<P.bar_delta2), ...
        min(v_hat_i) >= -1e-8, ...
        max(att(tail)) <= attitude_tolerance && max(ang(tail)) <= omega_tolerance, ...
        size(Phi_i,2)==P.m && max(vecnorm(Phi_i,2,2)) <= P.barPhi+1e-10, ...
        result.channel.InitialOK(i) && max(abs(s_i(1,:)-P.s0(:,i).')) < 1e-8 && ...
            max(abs(held(1,:)-[P.Sigma_0(:,i);P.Omega_0(:,i);P.s0(:,i);0; ...
                [P.Sigma_0;P.Omega_0]*(P.A(i,:).'/sum(P.A(i,:)))].')) < 1e-8];

    metrics(i,:) = [ ...
        att(end), ...
        ang(end), ...
        max(att(tail)), ...
        max(ang(tail)), ...
        max(abs(u_i),[],'all'), ...
        min(h,[],'all'), ...
        min(lambda,[],'all'), ...
        max(hnorm), ...
        max(v_hat_i), ...
        min(zeta_i), ...
        numel(event_times{i}), ...
        min_interval, ...
        mean_interval, ...
        max(sqrt(sum(s_i.^2,2))), ...
        max(vecnorm(sigma_i,2,2))];

    evtable = table(event_times{i},intervals, ...
        'VariableNames',{'EventTime_s','IntervalFromPrevious_s'});
    writetable(evtable,fullfile(destination,sprintf('F%d_events.csv',i)));
end

columns = {'FinalAttitudeError','FinalOmegaError','TailMaxAttitudeError', ...
    'TailMaxOmegaError','MaxCommandTorque','MinSaturationRatio', ...
    'MinInputChannel','MaxHnorm','MaxVhat','MinZeta', ...
    'EventCountAfterInitial','MinInterval_s','MeanInterval_s', ...
    'MaxCompositeError','MaxMRPNorm'};

result.MethodID = "Proposed";
result.metrics = array2table(metrics,'VariableNames',columns, ...
    'RowNames',cellstr(compose('F%d',1:N)));

result.checks = array2table(checks, ...
    'VariableNames',{'Finite','Saturation','SaturationAssumption','ChannelBounds', ...
    'ZetaNonnegative','Delta2Range','VhatNonnegative','TrackingNeighborhood', ...
    'NNBasis','InitialConditions'}, ...
    'RowNames',cellstr(compose('F%d',1:N)));

result.event_times = event_times;

result.event_integrity = Proposed_Validation_Tools('event',out,P);
result.dynamic = Proposed_Validation_Tools('dynamic',out,P,destination);

result.tail_mean_errors = ...
    Proposed_Validation_Tools('tail_mean',out,P);

result.all_pass = all(checks,'all') ...
    && all(result.offline.Positive) && result.proof.Passed && all(result.channel.Passed) ...
    && all(result.event_integrity.Passed) ...
    && all(result.dynamic.Passed);

result.attitude_tolerance = attitude_tolerance;
result.omega_tolerance = omega_tolerance;

writetable(result.metrics,fullfile(destination,'metrics.csv'),'WriteRowNames',true);
writetable(result.checks,fullfile(destination,'checks.csv'),'WriteRowNames',true);
writetable(result.event_integrity,fullfile(destination,'event_integrity.csv'),'WriteRowNames',true);

write_report(result,P,destination);
end


function plot_results(out,P,destination)

if ~exist(destination,'dir')
    mkdir(destination);
end

set(groot,'defaultAxesFontName','Microsoft YaHei', ...
    'defaultTextFontName','Microsoft YaHei');

N = size(P.A,1);
colors = lines(N);
[tl,L_state] = get_signal(out,'L_state');
labels = [cellstr(compose('F%d',1:N)),{'L'}];

f = figure('Visible','off','Color','w','Position',[100 100 1200 760]);
tiledlayout(2,3,'TileSpacing','compact');

for component = 1:3
    nexttile(component);
    hold on;
    for i = 1:N
        [t,x] = get_signal(out,sprintf('F%d_sigma',i));
        plot(t,x(:,component),'Color',colors(i,:),'LineWidth',1.1);
    end
    plot(tl,L_state(:,component),'k--','LineWidth',1.2);
    grid on;
    xlabel('Time (s)');
    ylabel(sprintf('MRP component %d',component));
    if component==1
        legend(labels,'Location','best');
    end

    nexttile(component+3);
    hold on;
    for i = 1:N
        [t,x] = get_signal(out,sprintf('F%d_omega',i));
        plot(t,x(:,component),'Color',colors(i,:),'LineWidth',1.1);
    end
    plot(tl,L_state(:,component+3),'k--','LineWidth',1.2);
    grid on;
    xlabel('Time (s)');
    ylabel(sprintf('Angular velocity %d (rad/s)',component));
end

sgtitle('Leader and follower attitude consensus');
save_plot(f,destination,'01_tracking');

f = figure('Visible','off','Color','w','Position',[100 100 1200 900]);
tiledlayout(3,N,'TileSpacing','compact');

for i = 1:N
    prefix = sprintf('F%d_',i);

    nexttile(i);
    [t,u_i] = get_signal(out,[prefix 'u']);
    plot(t,u_i);
    hold on;
    yline(P.u_max,'k--');
    yline(-P.u_max,'k--');
    grid on;
    title(sprintf('F%d control command',i));
    ylabel('N·m');

    nexttile(i+N);
    [t,u_sat_i] = get_signal(out,[prefix 'u_sat']);
    plot(t,u_sat_i);
    grid on;
    ylabel('Saturated control torque (N m)');

    nexttile(i+2*N);
    [t,h] = get_signal(out,[prefix 'h']);
    plot(t,h);
    hold on;
    yline(P.h_des,'r--','Design ratio');
    grid on;
    ylabel('Saturation factor h');
    xlabel('Time (s)');
end

sgtitle('Control command and saturation');
save_plot(f,destination,'02_control_saturation');

f = figure('Visible','off','Color','w','Position',[100 100 1200 820]);
tiledlayout(2,3,'TileSpacing','compact');

names = {'s','Hnorm','v_hat','zeta','delta_2','lambda'};
titles = {'Composite error norm','Estimated weight Frobenius norm','Scalar adaptive gain', ...
    'Dynamic threshold \zeta','State-dependent coefficient \delta_2','Effective channel gain'};

for j = 1:6
    nexttile;
    hold on;
    for i = 1:N
        [t,x] = get_signal(out,sprintf('F%d_%s',i,names{j}));
        if j==1
            x = vecnorm(x,2,2);
        end
        plot(t,x,'Color',colors(i,:));
    end
    title(titles{j});
    grid on;
    xlabel('Time (s)');
end

sgtitle('Adaptation and event-triggered states');
save_plot(f,destination,'03_adaptation_trigger_states');

f = figure('Visible','off','Color','w','Position',[100 100 1200 820]);
tiledlayout(N,2,'TileSpacing','compact');

for i = 1:N
    [~,held] = get_signal(out,sprintf('F%d_held',i));
    times = unique(held(held(:,10)>0,10));

    nexttile;
    stem(times,ones(size(times)),'.','Color',colors(i,:));
    ylim([0 1.3]);
    xlim([0 P.stop_time]);
    title(sprintf('F%d events, total %d',i,numel(times)));
    xlabel('Time (s)');
    grid on;

    nexttile;
    stem(times,diff([0;times]),'.','Color',colors(i,:));
    title('Inter-event intervals');
    xlabel('Event time (s)');
    ylabel('Interval (s)');
    grid on;
end

save_plot(f,destination,'04_event_intervals');

f = figure('Visible','off','Color','w','Position',[100 100 1400 700]);
tiledlayout(2,N);

for i = 1:N
    nexttile(i);
    [t,x] = get_signal(out,sprintf('F%d_u_b',i));
    plot(t,x);
    grid on;
    title(sprintf('F%d actuator bias fault',i));
    ylabel('N·m');
    xlabel('Time (s)');

    nexttile(i+N);
    [t,x] = get_signal(out,sprintf('F%d_rho',i));
    plot(t,x);
    grid on;
    title(sprintf('F%d disturbance',i));
    ylabel('N·m');
    xlabel('Time (s)');
end

save_plot(f,destination,'05_environment_inputs');

f = figure('Visible','off','Color','w','Position',[100 100 1100 480]);
tiledlayout(1,2);

for i = 1:N
    [t,sigma_i] = get_signal(out,sprintf('F%d_sigma',i));
    [~,omega_i] = get_signal(out,sprintf('F%d_omega',i));
    ld = get_leader_at_time(out,t);

    nexttile(1);
    hold on;
    plot(t,vecnorm(sigma_i-ld(:,1:3),2,2),'Color',colors(i,:));

    nexttile(2);
    hold on;
    plot(t,vecnorm(omega_i-ld(:,4:6),2,2),'Color',colors(i,:));
end

nexttile(1);
title('MRP tracking error norm');
grid on;
xlabel('Time (s)');
legend(labels(1:N));

nexttile(2);
title('Angular velocity tracking error norm');
grid on;
xlabel('Time (s)');
ylabel('rad/s');

save_plot(f,destination,'06_tracking_errors');
end


function [t,data] = get_signal(out,name)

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


function L_state = get_leader_at_time(out,t)

[tl,xl] = get_signal(out,'L_state');
[tl,idx] = unique(tl,'last');
xl = xl(idx,:);

assert(all(t>=tl(1)-1e-10 & t<=tl(end)+1e-10), ...
    'Follower time stamps lie outside the leader log.');

query = min(max(t(:),tl(1)),tl(end));
L_state = interp1(tl,xl,query,'linear');
end


function summary = tune_k1(P,gains)

if nargin < 2 || isempty(gains)
    gains = [7.5 7 6.5 6];
end

root = fileparts(mfilename('fullpath'));
model = 'Proposed';
load_system(fullfile(root,[model '.slx']));
mw = get_param(model,'ModelWorkspace');
originalP = getVariable(mw,'P');
settings = {'StopTime','MaxStep','RelTol','AbsTol','Dirty'};
valuesBefore = cellfun(@(name)get_param(model,name),settings,'UniformOutput',false);
restore = onCleanup(@() restore_model(model,mw,originalP,settings,valuesBefore));

rows = zeros(numel(gains),6);

for k = 1:numel(gains)
    Q = P;
    Q.k1 = repmat(gains(k),1,size(P.A,1));
    assignin(mw,'P',Q);

    set_param(model, ...
        'StopTime',num2str(Q.stop_time,17), ...
        'MaxStep',num2str(Q.max_step,17), ...
        'RelTol',num2str(Q.rel_tol,17), ...
        'AbsTol',num2str(Q.abs_tol,17));

    fprintf('\nTesting k1 = %.4g ...\n',gains(k));
    out = sim(model);

    destination = fullfile(root,'results','tuning', ...
        strrep(sprintf('k%.3g',gains(k)),'.','p'));
    result = analyze_results(out,Q,destination);

    rows(k,:) = [ ...
        gains(k), ...
        max(result.metrics.TailMaxAttitudeError), ...
        max(result.metrics.TailMaxOmegaError), ...
        min(result.metrics.MinSaturationRatio), ...
        sum(result.metrics.EventCountAfterInitial), ...
        result.all_pass];
end

summary = array2table(rows,'VariableNames', ...
    {'k1','WorstTailAttitudeError','WorstTailOmegaError', ...
    'WorstMinSaturationRatio','TotalEvents','AllPass'});

disp(summary);
writetable(summary,fullfile(root,'results','tuning','k1_summary.csv'));
end


function export_previews

root = fileparts(mfilename('fullpath'));
model = 'Proposed';
load_system(fullfile(root,[model '.slx']));

destination = fullfile(root,'model_preview');
if ~exist(destination,'dir')
    mkdir(destination);
end

systems = { ...
    model, ...
    [model '/F1'], ...
    [model '/F1/Dynamic_Event_Trigger'], ...
    [model '/F1/Event_Sample_Hold'], ...
    [model '/F1/Spacecraft_Dynamics']};

names = {'01_top_level','02_spacecraft','03_dynamic_trigger', ...
    '04_event_hold','05_dynamics'};

for k = 1:numel(systems)
    open_system(systems{k});
    print(['-s' systems{k}],'-dpng','-r160',fullfile(destination,[names{k} '.png']));
end

fprintf('Model preview exported to %s\n',destination);
end


function write_report(result,P,destination)

fid = fopen(fullfile(destination,'Validation_Report.md'),'w','n','UTF-8');
if fid < 0
    error('Cannot create the validation report.');
end
cleanup = onCleanup(@() fclose(fid));

N = size(P.A,1);

fprintf(fid,'# Numerical validation for four followers\n\n');
fprintf(fid,'Time: %s\n\n',char(datetime('now')));
fprintf(fid,'Profile: %s, p=%d, m=%d, duration %.3f s.\n\n', ...
    P.profile,P.p,P.m,P.stop_time);

if result.all_pass
    fprintf(fid,'**The %.6g s record passed the applicable checks.**\n\n',P.stop_time);
else
    fprintf(fid,'**At least one of the specified checks failed.**\n\n');
    if ~result.proof.Applicable
        fprintf(fid,'This order or switching test does not assess the full second-order network with event triggering enabled.\n\n');
    end
end

fprintf(fid,'| Metric |');
fprintf(fid,' F%d |',1:N);
fprintf(fid,'\n|---|');
for i = 1:N
    fprintf(fid,'---:|');
end
fprintf(fid,'\n');

labels = {'Final MRP error','Final angular velocity error','Peak MRP error in final 10 s', ...
    'Peak angular velocity error in final 10 s','Peak control command','Minimum h','Minimum lambda', ...
    'Maximum weight norm','Maximum adaptive bound','Minimum zeta','Event count', ...
    'Minimum inter-event interval (s)','Mean inter-event interval (s)','Peak composite error','Peak MRP norm'};

for j = 1:numel(labels)
    fprintf(fid,'| %s |',labels{j});
    fprintf(fid,' %.7g |',result.metrics{:,j});
    fprintf(fid,'\n');
end

fprintf(fid,'\nFinal 10 s tracking limits: MRP error norm <= %.3g and angular velocity error norm <= %.3g rad/s.\n\n', ...
    result.attitude_tolerance,result.omega_tolerance);

write_tail_mean_error_md( ...
    fid,result.tail_mean_errors,P.mean_recorded_length);

fprintf(fid,'# Experiment settings\n\n');

if isfield(P,'experiment_name')
    fprintf(fid,'Experiment directory: %s\n\n',P.experiment_name);
end
if isfield(P,'experiment_time')
    fprintf(fid,'Start time: %s\n\n',P.experiment_time);
end

fprintf(fid,'## 1. Network topology\n\n');
write_matrix_md(fid,'P.A',P.A);
write_matrix_md(fid,'P.B',P.B);
write_row_md(fid,'P.d',P.d);

fprintf(fid,'## 2. Chebyshev neural network\n\n');
write_scalar_md(fid,'P.p',P.p,'Highest polynomial order');
write_scalar_md(fid,'P.m',P.m,'Basis size, 1 + 6p');
write_scalar_md(fid,'P.barPhi',P.barPhi,'Upper bound on the basis norm');
write_vector_md(fid,'P.xmax',P.xmax,'Six input normalization bounds');
write_scalar_md(fid,'P.nn_enabled',P.nn_enabled,'Neural network enabled');

fprintf(fid,'## 3. Controller parameters\n\n');
write_scalar_md(fid,'P.r',P.r,'Composite error coefficient');
write_row_md(fid,'P.k1',P.k1);
write_scalar_md(fid,'P.epsilon_r',P.epsilon_r,'Robust regularization parameter');

fprintf(fid,'## 4. Neural network and scalar adaptation\n\n');
write_scalar_md(fid,'P.Theta_gain',P.Theta_gain,'Weight adaptation gain');
write_scalar_md(fid,'P.l_H',P.l_H,'Weight leakage coefficient');
write_scalar_md(fid,'P.xi',P.xi,'Scalar adaptation rate');
write_scalar_md(fid,'P.gamma_v',P.gamma_v,'Scalar leakage coefficient');
write_scalar_md(fid,'P.vhat0',P.vhat0,'Initial scalar adaptive gain');
write_scalar_md(fid,'P.eps_H',P.eps_H,'Lyapunov analysis parameter');
write_scalar_md(fid,'P.eps_v',P.eps_v,'Lyapunov analysis parameter');

fprintf(fid,'## 5. Dynamic event triggering\n\n');
write_scalar_md(fid,'P.eta',P.eta,'Offline Lyapunov weight on the dynamic threshold');
write_scalar_md(fid,'P.beta1',P.beta1,'Dynamic threshold decay rate');
write_scalar_md(fid,'P.beta2',P.beta2,'Delta feedback gain');
write_scalar_md(fid,'P.beta3',P.beta3,'Hyperbolic tangent modulation coefficient');
write_scalar_md(fid,'P.kappa',P.kappa,'Smoothing parameter');
write_scalar_md(fid,'P.delta_1',P.delta_1,'Event threshold constant');
write_scalar_md(fid,'P.c_delta',P.c_delta,'Range parameter for delta_2');
write_scalar_md(fid,'P.mu_1',P.mu_1,'Numerator in the delta_2 nonlinearity');
write_scalar_md(fid,'P.k_delta',P.k_delta,'Attitude error weighting coefficient');
write_scalar_md(fid,'P.epsilon_delta',P.epsilon_delta,'Denominator regularization for delta_2');
write_scalar_md(fid,'P.epsilon_t',P.epsilon_t,'Constant event threshold margin');
write_scalar_md(fid,'P.lambda_q',P.lambda_q,'Delta filter bandwidth');
write_scalar_md(fid,'P.zeta_0',P.zeta_0,'Initial dynamic threshold');
write_scalar_md(fid,'P.event_enabled',P.event_enabled,'Event triggering enabled');

fprintf(fid,'## 6. Saturation and input channels\n\n');
write_scalar_md(fid,'P.u_max',P.u_max,'Maximum torque per axis in N m');
write_scalar_md(fid,'P.h_des',P.h_des,'Design ratio for D, derived from actual effectiveness and fixed during the run');
write_row_md(fid,'P.D',P.D);
fprintf(fid,'\nOffline quantities are ordered F1-F4. Nominal effectiveness defines L and U. L_req is the larger of L and c_channel times D.\n\n');
write_scalar_md(fid,'P.L_fraction',P.L_fraction,'Lower bound ratio relative to the nominal denominator');
for key = {'D0','L','U','L_req','c_channel','theta_s','nu_H','lambda0_proof','rho_lambda_ub'}
    write_row_md(fid,['P.' key{1}],P.(key{1}));
end
f = result.proof;
a = result.channel;
fprintf(fid,'\n### Offline coefficients and local snapshots\n\n');
fprintf(fid,'Bz = %.10g, E = %.10g. A value of 1 denotes a pass and 0 a failure. Full configuration applicable: %d.\n\n', ...
    f.Bz,f.E,f.Applicable);
fprintf(fid,'|Follower|c_e|a_s|a_e|a_H|a_v|a_zeta|Positivity|alpha|g_snapshot|Snapshot coefficient below 1|\n');
fprintf(fid,'|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n');
for i = 1:N
    fprintf(fid,'|F%d|%.10g|%.10g|%.10g|%.10g|%.10g|%.10g|%d|%.10g|%.11g|%d|\n', ...
        i,result.offline{i,1:6},result.offline.Positive(i),f.alpha(i),f.g_snapshot(i),f.Snapshot(i));
end
fprintf(fid,'\n|Follower|Derived quantities|Bounds|Inertia|Theoretical initial value|First logged value|Event integrity|Final 10 s tracking|Dynamic inputs and density|\n');
fprintf(fid,'|---|---:|---:|---:|---:|---:|---:|---:|---:|\n');
for i = 1:N
    fprintf(fid,'|F%d|%d|%d|%d|%d|%d|%d|%d|%d|\n',i,f.Derived(i),f.Bounds(i),f.Inertia(i), ...
        f.Initial(i),a.InitialOK(i),result.event_integrity.Passed(i), ...
        result.checks.TrackingNeighborhood(i),result.dynamic.Passed(i));
end
fprintf(fid,'\n### Finite-horizon channel records by axis\n\n');
fprintf(fid,['Saturation checks the physical torque limit. SaturationAssumption checks h against L_req/(d Gamma) on each axis. ' ...
    'ChannelBounds compares lambda with d Gamma h and tests lambda >= L, lambda >= c_channel D and lambda <= U.\n\n']);
fprintf(fid,'|Follower|Minimum lambda/D|Lower margin|Upper margin|Saturation|Ratio|Channel bounds|Combined channel check|\n');
fprintf(fid,'|---|---:|---:|---:|---:|---:|---:|---:|\n');
for i = 1:N
    fprintf(fid,'|F%d|%.10g|%.10g|%.10g|%d|%d|%d|%d|\n',i,a.MinLambdaOverD(i), ...
        a.MarginLow(i),a.MarginHigh(i),a.SatOK(i),a.RatioOK(i),a.LambdaOK(i),a.Passed(i));
end
fprintf(fid,'\nMinimum lower margin %.10g, minimum upper margin %.10g. BelowHTimeFraction gives the fraction of time below the design ratio for comparison.\n\n', ...
    min(a.MarginLow),min(a.MarginHigh));
fprintf(fid,'The compatibility fields store the design ratio, original denominator, actual physical upper bound, midpoint and half-width. They are excluded from the current checks.\n\n');
write_scalar_md(fid,'P.h_required',P.h_required,'Compatibility design ratio');
write_row_md(fid,'P.lambda_lower',P.lambda_lower);
write_row_md(fid,'P.lambda_upper',P.lambda_upper);
write_row_md(fid,'P.lambda0',P.lambda0);
write_row_md(fid,'P.rho_lambda',P.rho_lambda);

fprintf(fid,'## 7. Spacecraft inertia\n\n');
for i = 1:size(P.J,3)
    write_matrix_md(fid,sprintf('P.J(:,:, %d)  %% F%d',i,i),P.J(:,:,i));
    write_matrix_md(fid,sprintf('P.Delta_J(:,:, %d) %% F%d',i,i),P.Delta_J(:,:,i));
    write_matrix_md(fid,sprintf('P.J_actual(:,:, %d) %% F%d',i,i),P.J_actual(:,:,i));
end
write_scalar_md(fid,'P.j_lower',P.j_lower,'Lower design bound on inertia eigenvalues');
write_scalar_md(fid,'P.j_upper',P.j_upper,'Upper design bound on inertia eigenvalues');

fprintf(fid,'## 8. Actuator effectiveness\n\n');
write_matrix_md(fid,'P.Gamma0',P.Gamma0);
write_matrix_md(fid,'P.Gamma',P.Gamma);

fprintf(fid,'## 9. Actuator bias fault\n\n');
write_matrix_md(fid,'P.U_b0',P.U_b0);
write_matrix_md(fid,'P.U_ba',P.U_ba);
write_matrix_md(fid,'P.nu_b',P.nu_b);
write_matrix_md(fid,'P.phi_b',P.phi_b);

fprintf(fid,'## 10. Lumped disturbance torque\n\n');
write_matrix_md(fid,'P.D_0_dist',P.D_0_dist);
write_matrix_md(fid,'P.D_a_dist',P.D_a_dist);
write_matrix_md(fid,'P.nu_d',P.nu_d);
write_matrix_md(fid,'P.phi_d',P.phi_d);

fprintf(fid,'## 11. Leader reference\n\n');
write_vector_md(fid,'P.leader_offset',P.leader_offset,'Three-axis MRP offset');
write_vector_md(fid,'P.leader_amp',P.leader_amp,'Three-axis MRP amplitude');
write_vector_md(fid,'P.leader_freq',P.leader_freq,'Angular frequency (rad/s)');
write_vector_md(fid,'P.leader_phase',P.leader_phase,'Initial phase (rad)');
write_vector_md(fid,'P.sigma_d',P.sigma_d,'Initial leader MRP');
write_vector_md(fid,'P.omega_d',P.omega_d,'Initial leader angular velocity (rad/s)');

fprintf(fid,'## 12. Initial states of the four followers\n\n');
write_matrix_md(fid,'P.Sigma_0',P.Sigma_0);
write_matrix_md(fid,'P.Omega_0',P.Omega_0);

fprintf(fid,'## 13. Solver settings\n\n');
write_scalar_md(fid,'P.stop_time',P.stop_time,'Stop time (s)');
write_scalar_md(fid,'P.max_step',P.max_step,'Maximum ode45 step (s)');
write_scalar_md(fid,'P.rel_tol',P.rel_tol,'Relative tolerance');
write_scalar_md(fid,'P.abs_tol',P.abs_tol,'Absolute tolerance');
write_scalar_md(fid,'mean_recorded_length', ...
    P.mean_recorded_length,'Length of the final averaging interval (s)');

fprintf(fid,'## 14. Derived initial states\n\n');
write_matrix_md(fid,'P.e10',P.e10);
write_matrix_md(fid,'P.e20',P.e20);
write_matrix_md(fid,'P.s0',P.s0);
write_row_md(fid,'P.q0',P.q0);

fprintf(fid,'A finite-horizon check cannot establish stability or exclude Zeno behavior.\n');
end


function write_tail_mean_error_md(fid,report,mean_recorded_length)

fprintf(fid,'## Mean absolute tracking errors over the final %.6g s\n\n', ...
    mean_recorded_length);

fprintf(fid,[ ...
    'Take absolute errors relative to the moving leader on each axis. ', ...
    'Integrate over the final %.6g s on the simulation time grid and average over the three axes. ', ...
    'This statistic is excluded from the pass/fail criteria.\n\n'], ...
    mean_recorded_length);

followers = report.Properties.RowNames;
N = height(report);

fprintf(fid,'| Metric |');
for i = 1:N
    fprintf(fid,' %s |',followers{i});
end

fprintf(fid,'\n|---|');
for i = 1:N
    fprintf(fid,'---:|');
end
fprintf(fid,'\n');

fprintf(fid,'| Three-axis MRP MAE |');
for i = 1:N
    fprintf(fid,' %.7g |',report.MeanAbsMRPError(i));
end
fprintf(fid,'\n');

fprintf(fid,'| Three-axis angular velocity MAE (rad/s) |');
for i = 1:N
    fprintf(fid,' %.7g |',report.MeanAbsOmegaError(i));
end

fprintf(fid,'\n\n');
end


function write_scalar_md(fid,name,value,description)
if nargin < 4
    description = '';
end
if isempty(description)
    fprintf(fid,'- `%s = %.15g`\n',name,value);
else
    fprintf(fid,'- %s = %.15g (%s).\n',name,value,description);
end
end


function write_row_md(fid,name,value)
fprintf(fid,'- `%s = %s`\n',name,mat2str(value,15));
end


function write_vector_md(fid,name,value,description)
if nargin < 4
    description = '';
end
txt = mat2str(value,15);
if isempty(description)
    fprintf(fid,'- `%s = %s`\n',name,txt);
else
    fprintf(fid,'- %s = %s (%s).\n',name,txt,description);
end
end


function write_matrix_md(fid,name,value)
fprintf(fid,'`%s = %s`\n\n',name,mat2str(value,15));
end


function save_plot(f,destination,name)
exportgraphics(f,fullfile(destination,[name '.png']),'Resolution',180);
close(f);
end


function restore_model(model,mw,P,settings,valuesBefore)
assignin(mw,'P',P);
for k = 1:numel(settings)
    set_param(model,settings{k},valuesBefore{k});
end
end
