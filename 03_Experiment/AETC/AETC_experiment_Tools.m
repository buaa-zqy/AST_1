function varargout = AETC_experiment_Tools(action,varargin)
% AETC simulation, analysis and export.
% Actions: run, analyze, plot, get_signal, get_leader, tune_k1, export_previews.
% Signals use F1-F4 in column order, with L_state as the time-varying leader.
% The model and both tool functions must be in the same folder as AETC_Main.

if nargin < 1
    error('Specify an action, e.g. AETC_experiment_Tools(''run'',P).');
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
model = 'AETC';
modelFile = fullfile(root,[model '.slx']);

if ~isfile(modelFile)
    error('Cannot find %s. Keep the model and this tool together.',modelFile);
end

if ~bdIsLoaded(model)
    load_system(modelFile);
end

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
checks = NaN(N,10);
event_times = cell(N,1);

for i = 1:N
    prefix = sprintf('F%d_',i);

    [t,sigma_i] = get_signal(out,[prefix 'sigma']);
    [~,omega_i] = get_signal(out,[prefix 'omega']);
    [~,u_i] = get_signal(out,[prefix 'u']);
    [~,u_sat_i] = get_signal(out,[prefix 'u_sat']);
    [~,h] = get_signal(out,[prefix 'h']);
    [~,lambda] = get_signal(out,[prefix 'lambda']);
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
    names = {'sigma','omega','u','u_sat','h','lambda','held','u_b','rho', ...
        'AETC_zeta','AETC_zeta_sample','AETC_p','AETC_c','AETC_q','AETC_f','AETC_g','AETC_r'};
    for j = 1:numel(names)
        [~,data] = get_signal(out,[prefix names{j}]);
        finite = finite && all(isfinite(data),'all');
    end

    checks(i,:) = [ ...
        finite, ...
        max(abs(u_sat_i),[],'all') <= P.u_max+1e-10, ...
        min(h,[],'all') >= P.h_required-1e-10, ...
        min(lambda,[],'all') >= P.lambda_lower(i)-1e-10 && ...
            max(lambda,[],'all') <= P.lambda_upper(i)+1e-10, ...
        NaN, ...
        NaN, ...
        NaN, ...
        max(att(tail)) <= attitude_tolerance && max(ang(tail)) <= omega_tolerance, ...
        NaN, ...
        max(abs(sigma_i(1,:)-P.Sigma_0(:,i).')) < 1e-8 && ...
            max(abs(omega_i(1,:)-P.Omega_0(:,i).')) < 1e-8 && ...
            max(abs(held(1,:)-[P.Sigma_0(:,i);P.Omega_0(:,i);zeros(3,1);0; ...
                zeros(6,1);P.AETC.z0(:,i)].')) < 1e-8 && ...
            initial_AETC_check(out,prefix,P,i)];

    metrics(i,:) = [ ...
        att(end), ...
        ang(end), ...
        max(att(tail)), ...
        max(ang(tail)), ...
        max(abs(u_i),[],'all'), ...
        min(h,[],'all'), ...
        min(lambda,[],'all'), ...
        NaN, ...
        NaN, ...
        NaN, ...
        numel(event_times{i}), ...
        min_interval, ...
        mean_interval, ...
        NaN, ...
        max(vecnorm(sigma_i,2,2))];

    evtable = table(event_times{i},intervals, ...
        'VariableNames',{'EventTime_s','IntervalFromPrevious_s'});
    writetable(evtable,fullfile(destination,sprintf('F%d_events.csv',i)));
end

columns = {'FinalAttitudeError','FinalOmegaError','TailMaxAttitudeError', ...
    'TailMaxOmegaError','MaxCommandTorque','MinSaturationRatio', ...
    'MinInputChannel','MaxHnorm','MaxVhat','MinChi', ...
    'EventCountAfterInitial','MinInterval_s','MeanInterval_s', ...
    'MaxCompositeError','MaxMRPNorm'};

result.MethodID = "AETC";
result.metrics = array2table(metrics,'VariableNames',columns, ...
    'RowNames',cellstr(compose('F%d',1:N)));

result.checks = array2table(checks, ...
    'VariableNames',{'Finite','Saturation','SaturationAssumption','ChannelBounds', ...
    'ChiNonnegative','Delta2Range','VhatNonnegative','TrackingNeighborhood', ...
    'NNBasis','InitialConditions'}, ...
    'RowNames',cellstr(compose('F%d',1:N)));

for i=1:N
    [~,lp]=get_signal(out,sprintf('F%d_AETC_p',i));
    [~,lc]=get_signal(out,sprintf('F%d_AETC_c',i));
    result.metrics.LiPInitial(i)=lp(1);
    result.metrics.LiPFinal(i)=lp(end);
    result.metrics.LiCMax(i)=max(lc);
    result.metrics.LiGrowthFactor(i)=lp(end)/lp(1);
    result.metrics.LiPMax(i)=max(lp);
    result.metrics.LiCInitial(i)=lc(1);result.metrics.LiCFinal(i)=lc(end);
    intervals=diff([0;event_times{i}]);
    if isempty(intervals),result.metrics.MaxInterval_s(i)=NaN;else,result.metrics.MaxInterval_s(i)=max(intervals);end
end
result.event_times = event_times;

result.offline = AETC_Validation_Tools('parameters',P);
result.event_integrity = AETC_Validation_Tools('event',out,P);
result.dynamic = AETC_Validation_Tools('dynamic',out,P,destination);

result.tail_mean_errors = ...
    AETC_Validation_Tools('tail_mean',out,P);
tailColumns=result.tail_mean_errors.Properties.VariableNames(3:end);
for k=1:numel(tailColumns)
    result.metrics.(tailColumns{k})=result.tail_mean_errors.(tailColumns{k});
end

result.all_pass = all(checks(:,[1:4 8 10]),'all') ...
    && all(result.offline.Positive) ...
    && all(result.event_integrity.Passed) ...
    && all(result.dynamic.Passed);

result.attitude_tolerance = attitude_tolerance;
result.omega_tolerance = omega_tolerance;

writetable(result.metrics,fullfile(destination,'metrics.csv'),'WriteRowNames',true);
writetable(result.checks,fullfile(destination,'checks.csv'),'WriteRowNames',true);
writetable(result.event_integrity,fullfile(destination,'event_integrity.csv'),'WriteRowNames',true);

write_report(result,P,destination);
end


function passed=initial_AETC_check(out,prefix,P,i)
[~,z]=get_signal(out,[prefix 'AETC_zeta']);
[~,zk]=get_signal(out,[prefix 'AETC_zeta_sample']);
[~,zs]=get_signal(out,[prefix 'AETC_zeta_sample_state']);
[~,qk]=get_signal(out,[prefix 'AETC_qsample']);
[~,lp]=get_signal(out,[prefix 'AETC_p']);
passed=max(abs([z(1,:);zk(1,:);zs(1,:)]-P.AETC.z0(:,i).'),[],'all')<1e-8 ...
    && abs(qk(1)-P.AETC.qsample0(i))<1e-8 && abs(lp(1)-P.AETC.p0(i))<1e-8;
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
    yline(P.h_required,'r--');
    grid on;
    ylabel('Saturation factor h');
    xlabel('Time (s)');
end

sgtitle('Control command and saturation');
save_plot(f,destination,'02_control_saturation');

f = figure('Visible','off','Color','w','Position',[100 100 1200 820]);
tiledlayout(2,3,'TileSpacing','compact');

names = {'AETC_p','AETC_c','AETC_q','AETC_f','AETC_g','AETC_r'};
titles = {'AETC integral gain p','AETC feedback gain c','AETC quadratic form q', ...
    'Trigger function f','Trigger function g','Trigger function r'};

for j = 1:6
    nexttile;
    hold on;
    for i = 1:N
        [t,x] = get_signal(out,sprintf('F%d_%s',i,names{j}));
        plot(t,x,'Color',colors(i,:));
    end
    title(titles{j});
    grid on;
    xlabel('Time (s)');
end

sgtitle('AETC Design I, continuous gain and three trigger functions');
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
error('AETC:UndefinedK1Tuning','The compatibility action tune_k1 is unavailable because AETC has no k1 gain. Choose an AETC parameter.');
end


function export_previews

root = fileparts(mfilename('fullpath'));
model = 'AETC';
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

fprintf(fid,'# AETC Design I validation for spacecraft dynamics\n\n');
fprintf(fid,'Time: %s\n\n',char(datetime('now')));
fprintf(fid,'Profile: %s, duration %.3f s.\n\n',P.profile,P.stop_time);

if P.AETC.smooth_w
 directionName='boundary-layer direction from Remark 8';
else
 directionName='ideal normalized direction in Eq. (53)';
end
fprintf(fid,'Li et al. (2021), Design I, adapted to nonlinear MRP dynamics, faults, saturation and asynchronous neighbor broadcasts. Only F1 receives L directly. The controller uses the Design I feedback and the %s.\n\n',directionName);
fprintf(fid,'The Riccati design uses the common nominal linear model. The nonlinear plant does not meet the homogeneous linear and matched leader assumptions. The original stability and Zeno results therefore cannot be inferred. Smooth direction=%d, boundary layer=%g. This approximation generally supports an ultimate boundedness discussion only.\n\n',P.AETC.smooth_w,P.AETC.epsilon_w);
fprintf(fid,'Inapplicable composite, weight, adaptive bound, threshold and basis diagnostics are NaN and excluded. Counts omit initialization at t=0. Continuous adaptation of p allows torque to vary between events.\n\n');
if result.all_pass
    fprintf(fid,'**All automated numerical checks passed.**\n\n');
else
    fprintf(fid,'**At least one of the specified checks failed.**\n\n');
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
    'Maximum weight norm (N/A)','Maximum adaptive bound (N/A)','Minimum dynamic threshold (N/A)','Event count', ...
    'Minimum inter-event interval (s)','Mean inter-event interval (s)','Maximum composite error (N/A)','Peak MRP norm'};

for j = 1:numel(labels)
    fprintf(fid,'| %s |',labels{j});
    fprintf(fid,' %.7g |',result.metrics{:,j});
    fprintf(fid,'\n');
end

fprintf(fid,'\nFinal 10 s tracking limits: MRP error norm <= %.3g and angular velocity error norm <= %.3g rad/s.\n\n', ...
    result.attitude_tolerance,result.omega_tolerance);

write_tail_mean_error_md( ...
    fid,result.tail_mean_errors,P.mean_recorded_length);

fprintf(fid,'## AETC parameters, implementation and continuous gain\n\n');
fprintf(fid,'Parameter assumptions passed=%d. Trigger, atomic hold and torque replay passed=%d. Dynamic input and finite nondecreasing gain checks passed=%d. Positive covers design and implementation assumptions only.\n\n',all(result.offline.Positive),all(result.event_integrity.Passed),all(result.dynamic.Passed));
fprintf(fid,'| Follower | Initial p | Final p | Maximum c | Growth factor of p | Saturation fraction | Low h fraction |\n|---|---:|---:|---:|---:|---:|---:|\n');
for i=1:N
 fprintf(fid,'| F%d | %.8g | %.8g | %.8g | %.8g | %.8g | %.8g |\n',i,result.metrics.LiPInitial(i),result.metrics.LiPFinal(i),result.metrics.LiCMax(i),result.metrics.LiGrowthFactor(i),result.dynamic.SaturatedTimeFraction(i),result.dynamic.BelowHTimeFraction(i));
end
fprintf(fid,'\n### Event attribution and numerical risks\n\n');
fprintf(fid,'| Follower | f | g | r | Intervals below 10 ns | Neighbor changes | Repeated snapshots | Saturation residual |\n|---|---:|---:|---:|---:|---:|---:|---:|\n');
for i=1:N
 e=result.event_integrity;
 fprintf(fid,'| F%d | %d | %d | %d | %d | %d | %d | %.8g |\n',i,e.EventsFromF(i),e.EventsFromG(i),e.EventsFromR(i),e.IntervalsBelow10ns(i),e.NearEventsWithNeighborCacheJump(i),e.NearEventsWithDuplicateAETCSnapshot(i),e.SaturationFormulaError(i));
end
fprintf(fid,'\nCauses can overlap and are evaluated at the pre-event state port. All near-coincident events are retained without imposing a dwell time. Formula and hold checks cannot establish step-size independence or exclude Zeno behavior.\n\n');
fprintf(fid,'\nThe gain has no leakage or clipping. Finite nondecreasing behavior on this interval cannot establish a global bound. Residual disturbances can cause growth as in Remark 9. See event_integrity.csv for detailed residuals.\n\n');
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

fprintf(fid,'## 2. AETC controller and triggering parameters\n\n');
fprintf(fid,'\nAETC controller settings:\n\n');
for key={'a','b','alpha','mu','epsilon_w','smooth_w','Psi','Phi','Gamma_trigger','vartheta0','theta0','chi0','lambda_vartheta','lambda_theta','lambda_chi','reference_torque_peak','environment_bound'}
 write_scalar_md(fid,['P.AETC.' key{1}],P.AETC.(key{1}),'Scenario design value or offline diagnostic, independent of the original paper settings');
end
write_row_md(fid,'P.AETC.p0',P.AETC.p0);
for key={'Jref','A_lin','B_lin','Q','R','Pric','K','z0'}
 write_matrix_md(fid,['P.AETC.' key{1}],P.AETC.(key{1}));
end
fprintf(fid,'The offline reference torque explains the scale of mu and provides no feedforward. Input magnitudes and effectiveness alone do not show that saturation and unmatched terms can be overcome. Unused slots of the 22-state hold are zero.\n\n');
write_scalar_md(fid,'P.event_enabled',P.event_enabled,'Event or continuous communication switch');
fprintf(fid,'## 6. Saturation and input channels\n\n');
write_scalar_md(fid,'P.u_max',P.u_max,'Maximum torque per axis in N m');
write_scalar_md(fid,'P.h_required',P.h_required,'Minimum desired saturation ratio');
write_row_md(fid,'P.lambda_lower',P.lambda_lower);
write_row_md(fid,'P.lambda_upper',P.lambda_upper);

fprintf(fid,'## 7. Spacecraft inertia\n\n');
for i = 1:size(P.J,3)
    write_matrix_md(fid,sprintf('P.J(:,:, %d)  %% F%d',i,i),P.J(:,:,i));
    write_matrix_md(fid,sprintf('P.Delta_J(:,:, %d) %% F%d',i,i),P.Delta_J(:,:,i));
    write_matrix_md(fid,sprintf('P.J_actual(:,:, %d) %% F%d',i,i),P.J_actual(:,:,i));
end
write_scalar_md(fid,'P.j_lower',P.j_lower,'Lower design bound on inertia eigenvalues');
write_scalar_md(fid,'P.j_upper',P.j_upper,'Upper design bound on inertia eigenvalues');

fprintf(fid,'## 8. Actuator effectiveness\n\n');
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
fprintf(fid,'| Follower | MRP 1 | MRP 2 | MRP 3 | Angular velocity 1 | Angular velocity 2 | Angular velocity 3 |\n|---|---:|---:|---:|---:|---:|---:|\n');
for i=1:N
    fprintf(fid,'| %s | %.8g | %.8g | %.8g | %.8g | %.8g | %.8g |\n',followers{i},report{i,3:8});
end
fprintf(fid,'\nAxis values use interpolation and integration over physical time. The summary also reports the mean over all axes.\n\n');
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
