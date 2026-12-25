function varargout = TTC_experiment_Tools(action,varargin)
% TTC simulation, analysis and export.
% Actions: run, analyze, plot, get_signal, get_leader.
% Signals use F1-F4 in column order, with L_state as the time-varying leader.
% The model and both tool functions must be in the same folder as TTC_Main.

switch lower(string(action))
    case "run"
        [varargout{1:nargout}] = run_experiment(varargin{:});
    case "analyze"
        varargout{1} = analyze_results(varargin{:});
    case "plot"
        plot_results(varargin{:});
    case "get_signal"
        [varargout{1},varargout{2}] = get_signal(varargin{:});
    case "get_leader"
        varargout{1} = get_leader_at_time(varargin{:});
    otherwise
        error('Unknown action: %s.',string(action));
end
end


function [R,out,destination] = run_experiment(P,options)
if nargin<2, options=struct; end
if ~isfield(options,'Label') || isempty(options.Label), options.Label=P.profile; end
if ~isfield(options,'Plot'), options.Plot=true; end
if ~isfield(options,'SaveRaw'), options.SaveRaw=false; end
if ~isfield(options,'Validate'), options.Validate=true; end

root = fileparts(mfilename('fullpath'));
model = 'TTC';
modelFile = fullfile(root,[model '.slx']);
assert(isfile(modelFile),'Cannot find %s.',modelFile);

wasLoaded = bdIsLoaded(model);
if ~wasLoaded, load_system(modelFile); end
assert_model_path(model,modelFile);
mw = get_param(model,'ModelWorkspace');
oldP = getVariable(mw,'P');
fields = {'StopTime','MaxStep','RelTol','AbsTol'};
oldSettings = cellfun(@(f)get_param(model,f),fields,'UniformOutput',false);
oldDirty = get_param(model,'Dirty');
cleanup = onCleanup(@() restore_model_state(model,oldP,fields,oldSettings,oldDirty,wasLoaded));

assignin(mw,'P',P);
set_param(model,'StopTime',num2str(P.stop_time,17),'MaxStep',num2str(P.max_step,17), ...
    'RelTol',num2str(P.rel_tol,17),'AbsTol',num2str(P.abs_tol,17));

if options.Validate
    parameterReport = TTC_Validation_Tools('parameters',P);
    semanticsReport = TTC_Validation_Tools('semantics',P);
else
    parameterReport = struct('Passed',false,'NotExecuted',true);
    semanticsReport = struct('Passed',false,'NotExecuted',true);
end

resultsRoot = fullfile(root,'results');
if ~exist(resultsRoot,'dir'), mkdir(resultsRoot); end
destination = make_unique_result_folder(resultsRoot,char(options.Label));
mkdir(destination);
startTime = datetime('now');
[~,P.experiment_name] = fileparts(destination);
P.experiment_time = char(datetime(startTime,'Format','yyyy-MM-dd HH:mm:ss'));

fprintf('\nRunning %s, StopTime=%.6g s, MaxStep=%.6g s.\n',model,P.stop_time,P.max_step);
tic;
out = sim(model);
elapsed = toc;

R = analyze_results(out,P,destination);
R.ElapsedSeconds = elapsed;
R.StartTime = startTime;
R.ParameterValidation = parameterReport;
R.SemanticsValidation = semanticsReport;
if options.Validate
    R.EventValidation = TTC_Validation_Tools('event',out,P);
    writetable(R.EventValidation.Table,fullfile(destination,'event_integrity.csv'),'WriteRowNames',true);
else
    R.EventValidation = struct('Passed',false,'NotExecuted',true);
end

R.ValidationExecuted = logical(options.Validate);
R.TrackingPassed = all(R.Metrics.TailMRP<=0.01 & R.Metrics.TailOmega<=0.01);
R.AssumptionDiagnosticsPassed = all(R.Assumptions.DeltaLowerBoundPassed);
R.AllPass = R.ValidationExecuted && all(R.Checks.ImplementationPassed) ...
    && parameterReport.Passed && semanticsReport.Passed && R.EventValidation.Passed ...
    && all(R.Dynamic.Passed) && R.TrackingPassed && R.AssumptionDiagnosticsPassed;

if options.Plot
    plot_results(out,P,destination);
end
write_report(destination,P,R,options);

fprintf('Simulation completed in %.2f s.\n',elapsed);
fprintf('Experiment folder: %s\n',P.experiment_name);
fprintf('Results: %s\n',destination);
disp(R.Metrics);
if R.AllPass
    fprintf('All finite-horizon checks passed.\n');
else
    fprintf('One or more checks failed or were skipped. See the validation report.\n');
end
end


function R = analyze_results(out,P,destination)
if nargin<3 || isempty(destination)
    destination = tempname;
    mkdir(destination);
elseif ~exist(destination,'dir')
    mkdir(destination);
end

metric=zeros(4,18);
check=zeros(4,11);
diagnostic=zeros(4,4);
R.Events=cell(4,1);

for i=1:4
    prefix=sprintf('F%d_',i);
    [t,sigma_i]=get_signal(out,[prefix 'sigma']);
    [~,omega_i]=get_signal(out,[prefix 'omega']);
    [~,u_i]=get_signal(out,[prefix 'u']);
    [~,u_sat_i]=get_signal(out,[prefix 'u_sat']);
    [~,h]=get_signal(out,[prefix 'h']);
    [~,lambda]=get_signal(out,[prefix 'lambda']);
    [~,held]=get_signal(out,[prefix 'held']);
    [~,chi]=get_signal(out,[prefix 'chi']);
    [~,u_b_i]=get_signal(out,[prefix 'u_b']);
    [~,dist]=get_signal(out,[prefix 'rho']);
    [~,state]=get_signal(out,[prefix 's']);
    [~,tilde]=get_signal(out,[prefix 'tilde']);
    [~,fun]=get_signal(out,[prefix 'trigger_f']);
    [~,dchi]=get_signal(out,[prefix 'dchi']);

    L_state=get_leader_at_time(out,t);
    attitude=vecnorm(sigma_i-L_state(:,1:3),2,2);
    angular=vecnorm(omega_i-L_state(:,4:6),2,2);

    ev=unique(held(held(:,10)>0,10));
    interval=diff([0;ev]);
    R.Events{i}=ev;
    writetable(table(ev,interval,'VariableNames',{'EventTime_s','IntervalFromPrevious_s'}), ...
        fullfile(destination,sprintf('F%d_events.csv',i)));

    [tu,iu]=unique(t,'last');
    duration=tu(end)-tu(1);
    assert(duration>0,'Simulation duration must be positive.');
    dt=diff(tu);
    uu=u_i(iu,:); us=u_sat_i(iu,:);
    sat=any(abs(uu)>P.u_max+1e-10,2);
    zero=all(abs(uu)<1e-12,2);

    tail=t>=max(t(1),P.stop_time-10);
    settled=attitude<=0.01 & angular<=0.01;
    lastbad=find(~settled,1,'last');
    if isempty(lastbad)
        settling=0;
    elseif lastbad==numel(t)
        settling=NaN;
    else
        settling=t(lastbad+1);
    end
    if isfinite(settling) && P.stop_time-settling<10, settling=NaN; end

    if isempty(interval)
        minint=NaN; meanint=NaN;
    else
        minint=min(interval); meanint=mean(interval);
    end

    Ju1=sum(dt.*sum(abs(us(1:end-1,:)),2));
    Ju2=sum(dt.*sum(us(1:end-1,:).^2,2));

    metric(i,:)=[max(attitude(tail)),max(angular(tail)), ...
        sqrt(trapz(tu,attitude(iu).^2)/duration),sqrt(trapz(tu,angular(iu).^2)/duration), ...
        settling,numel(ev),meanint,minint,max(abs(u_i),[],'all'),max(abs(u_sat_i),[],'all'), ...
        sum(dt.*sat(1:end-1))/duration,sum(dt.*zero(1:end-1))/duration,Ju1,Ju2, ...
        min(h,[],'all'),min(lambda,[],'all'),sum(interval<1e-3),NaN];

    finite=all(isfinite([sigma_i omega_i u_i u_sat_i h lambda chi held u_b_i dist state tilde fun dchi]),'all');
    limit=max(abs(u_sat_i),[],'all')<=P.u_max+1e-10;
    eb=P.U_b0(:,i).'+P.U_ba(:,i).'.*sin(t*P.nu_b(:,i).'+P.phi_b(:,i).');
    ed=P.D_0_dist(:,i).'+P.D_a_dist(:,i).'.*sin(t*P.nu_d(:,i).'+P.phi_d(:,i).');
    environmentCorrect=max(abs(u_b_i-eb),[],'all')<1e-12 && max(abs(dist-ed),[],'all')<1e-12;

    own=diff(held(:,10))>0;
    offHold=sum(any(abs(diff(held))>1e-10,2) & ~own);
    offControl=sum(any(abs(diff(u_i))>1e-10,2) & ~own);
    controlHoldError=max(abs(u_i-held(:,17:19)),[],'all');

    C=P.TTC;
    triggerError=NaN;
    resetError=0;
    changed=[1;find(own)+1];
    for k=changed.'
        tk=held(k,10);
        [sd,wd]=reference_state_local(tk,P);
        localLeader=[sd;wd]*P.B(i,i);
        packet=event_packet_local(sigma_i(k,:).',omega_i(k,:).',held(k,11:16).',localLeader,tk,i,P);
        resetError=max(resetError,max(abs(held(k,:).'-packet)));
    end
    zeroFlagErrors=sum(abs(held(:,23))>1e-12);

    requiredAlpha=NaN;
    minEffectiveAxis=min(P.Gamma(:,i).'.*h,[],'all');
    deltaPassed=minEffectiveAxis>=C.delta(i);
    diagnostic(i,:)=[requiredAlpha C.alpha_c(i) minEffectiveAxis deltaPassed];

    passed=finite && limit && environmentCorrect && offHold==0 && offControl==0 && ...
        controlHoldError<1e-8 && resetError<1e-6 && ...
        zeroFlagErrors==0;
    check(i,:)=[finite limit environmentCorrect offHold offControl controlHoldError ...
        resetError triggerError zeroFlagErrors NaN passed];
end

rows=cellstr(compose('F%d',1:4));
R.Metrics=array2table(metric,'VariableNames',{'TailMRP','TailOmega','RMSMRP','RMSOmega', ...
    'SettlingTime','Events','MeanInterval','MinInterval','PeakU','PeakUsat','SaturationFraction', ...
    'ZeroControlFraction','Ju1','Ju2','MinH','MinLambda','IntervalsBelow1ms','MinChi'},'RowNames',rows);
R.Checks=array2table(check,'VariableNames',{'Finite','SaturationLimit','EnvironmentCorrect', ...
    'OffEventHoldChanges','OffEventControlChanges','ControlHoldError','ResetPacketError', ...
    'TriggerFormulaError','ZeroFlagErrors','ChiNonnegative','ImplementationPassed'},'RowNames',rows);
R.Assumptions=array2table(diagnostic,'VariableNames',{'RequiredAlphaOnObservedFlow','AssignedAlpha', ...
    'MinEffectiveAxis','DeltaLowerBoundPassed'},'RowNames',rows);
R.Method=2024; % Reference year retained for existing callers.
R.MethodID="TTC";
R.FrequencyHz=P.TTC.f_c_Hz;
if R.FrequencyHz==2.8
    R.MethodID="TTC_2p8Hz";
elseif R.FrequencyHz==0.5
    R.MethodID="TTC_0p5Hz";
end
R.TailMeanErrors = ...
    TTC_Validation_Tools('tail_mean',out,P);
writetable(R.Metrics,fullfile(destination,'metrics.csv'),'WriteRowNames',true);
writetable(R.Checks,fullfile(destination,'checks.csv'),'WriteRowNames',true);
R.Dynamic = dynamic_output_diagnostics(out,P,destination);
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
    grid on;
    ylabel('Saturation factor h');
    xlabel('Time (s)');
end

sgtitle('Control command and saturation');
save_plot(f,destination,'02_control_saturation');

f = figure('Visible','off','Color','w','Position',[100 100 1200 820]);
tiledlayout(2,3,'TileSpacing','compact');

names = {'e_1','e_2','s','s_k','u','event_time'};
titles = {'Attitude consensus error norm','Angular velocity consensus error norm','Current composite error norm','Sampled composite error norm','Held control norm','Latest periodic update time'};

for j = 1:6
    nexttile;
    hold on;
    for i = 1:N
        [t,x] = get_signal(out,sprintf('F%d_%s',i,names{j}));
        if j<=5
            x = vecnorm(x,2,2);
        end
        plot(t,x,'Color',colors(i,:));
    end
    title(titles{j});
    if j==1, legend(labels(1:N),'Location','best'); end
    grid on;
    xlabel('Time (s)');
end

sgtitle(sprintf('TTC (%.15g Hz), current error and periodic control',P.TTC.f_c_Hz));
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
    title(sprintf('F%d periodic updates excluding initialization, total %d',i,numel(times)));
    xlabel('Time (s)');
    grid on;

    nexttile;
    stem(times,diff([0;times]),'.','Color',colors(i,:));
    title('Periodic update intervals');
    xlabel('Periodic update time (s)');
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
try
    logs=out.logsout;
catch
    error('SimulationOutput has no logsout.');
end
element=logs.getElement(name);
if isempty(element), error('Missing logsout signal: %s.',name); end
ts=element.Values;
t=ts.Time(:);
if ts.IsTimeFirst
    data=reshape(ts.Data,numel(t),[]);
else
    data=reshape(ts.Data,[],numel(t)).';
end
end


function L_state = get_leader_at_time(out,t)
[tl,xl]=get_signal(out,'L_state');
[tl,idx]=unique(tl,'last'); xl=xl(idx,:);
assert(all(t>=tl(1)-1e-10 & t<=tl(end)+1e-10),'Requested time lies outside the leader log.');
query=min(max(t(:),tl(1)),tl(end));
L_state=interp1(tl,xl,query,'linear');
end


function write_report(destination,P,R,options)
fid=fopen(fullfile(destination,'Validation_Report.md'),'w','n','UTF-8');
assert(fid>=0,'Cannot create the validation report.');
cleanup=onCleanup(@() fclose(fid));
N=size(P.A,1);
fprintf(fid,'# TTC numerical validation\n\n');
fprintf(fid,'Time: %s\n\n',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')));
fprintf(fid,'Profile: %s, duration %.3f s.\n\n',P.profile,P.stop_time);
model='TTC';
solver=get_param(model,'Solver'); solverType=get_param(model,'SolverType');
zeroControl=get_param(model,'ZeroCrossControl'); zeroAlgorithm=get_param(model,'ZeroCrossAlgorithm');
if R.ValidationExecuted && R.ParameterValidation.Passed && R.SemanticsValidation.Passed && ...
        ismember(P.TTC.f_c_Hz,[2.8 0.5]) && P.stop_time==360 && ...
        P.mean_recorded_length==30 && P.max_step==1e-3 && P.rel_tol==1e-6 && P.abs_tol==1e-8 && ...
        strcmp(solver,'ode45') && strcmp(solverType,'Variable-step') && ...
        strcmp(zeroControl,'EnableAll') && strcmp(zeroAlgorithm,'Nonadaptive')
    condition='360 s nominal scenario';
else
    condition=sprintf('Current duration %.15g s (Xie et al. used 60 s)',P.stop_time);
end
fprintf(fid,'Case 1, %s, %.15g Hz, period %.15g s. Equation (31) uses the current state at each sampling instant followed by a zero-order hold. This implementation follows the published conditions. No equivalence to private source code is claimed.\n\n',condition,P.TTC.f_c_Hz,P.TTC.T_c_s);
fprintf(fid,'Threshold, trigger and frozen-neighbor alpha diagnostics are inapplicable (NaN) and excluded from Case 1 checks.\n\n');
if R.AllPass
    fprintf(fid,'**All automated numerical checks passed.**\n\n');
else
    fprintf(fid,'**One or more checks failed or were skipped.**\n\n');
end
labels={'Peak MRP error in final 10 s','Peak angular velocity error in final 10 s (rad/s)', ...
    'MRP tracking RMS','Angular velocity tracking RMS (rad/s)','Settling time (s)','Periodic updates excluding initialization', ...
    'Mean periodic interval (s)','Minimum periodic interval (s)','Peak control command (N m)','Peak saturated torque (N m)', ...
    'Saturation fraction','Zero control fraction','Ju1 / N·m·s','Ju2 / (N·m)²·s', ...
    'Minimum h','Minimum effective input channel','Periodic intervals below 1 ms','Minimum dynamic threshold (N/A)'};
write_node_table_md(fid,R.Metrics,labels);
write_tail_mean_error_md( ...
    fid,R.TailMeanErrors,P.mean_recorded_length);
fprintf(fid,'\nFinal 10 s tracking limits: MRP norm <= 0.01, angular velocity norm <= 0.01 rad/s. Passed: %d.\n\n',R.TrackingPassed);
fprintf(fid,'Settling time requires both errors to remain within limits thereafter for at least 10 s. NaN indicates the criterion was unmet. Periodic CSV and Events exclude initialization. The first interval starts at zero. The periodic checks include t=0 in control evaluations. No new update occurs at the terminal boundary. Fractions are time-weighted.\n\n');
fprintf(fid,'## TTC checks\n\n');
fprintf(fid,'- Finite logs, saturation and control implementation passed: %d.\n',all(R.Checks.ImplementationPassed));
if options.Validate
    fprintf(fid,'- Parameters and derived gains passed: %d.\n',R.ParameterValidation.Passed);
    fprintf(fid,'- Case 1 live neighbor, Eq. (31) and initialization passed: %d.\n',R.SemanticsValidation.Passed);
    fprintf(fid,'- Clock, synchronization, Eq. (31) replay and hold passed: %d.\n',R.EventValidation.Passed);
    fprintf(fid,'- Topology and reference log checks passed: %d.\n\n',all(R.EventValidation.Topology.Passed));
write_node_table_md(fid,R.EventValidation.Table,{'Control evaluations including t=0','Minimum period (s)','Maximum period (s)','Off-grid packet changes','Off-grid control changes','Control hold residual','Periodic packet residual','Eq. (31) residual','Periodic alignment error','Synchronization error','Control evaluation count error','Periodic implementation passed'});
else
    fprintf(fid,'- Parameter, semantics and event checks were skipped for this call.\n');
end
fprintf(fid,'\n- Fault and disturbance formulas and variability passed: %d.\n',all(R.Dynamic.Passed));
fprintf(fid,'- Per-axis lower bound passed (alpha N/A): %d.\n\n',R.AssumptionDiagnosticsPassed);
write_node_table_md(fid,R.Assumptions,{'Frozen-neighbor alpha diagnostic (N/A)','Configured alpha','Minimum Gamma h per axis','Axis delta bound passed'});
fprintf(fid,'\nCase 1 excludes the frozen-neighbor alpha check from Case 2 (NaN). The per-axis Gamma h criterion differs from the matrix norm bound in the paper. The summary includes diagnostic failures under the original parameters independently of implementation checks.\n\n');
fprintf(fid,'## Dynamic inputs and periodic update density\n\n');
write_node_table_md(fid,R.Dynamic,{'Peak bias residual','Peak disturbance residual','Smallest axis bias range', ...
    'Smallest axis disturbance range','Saturation fraction','Fraction with an axis below delta', ...
    'Periodic intervals below 1 ms','Peak periodic updates in a closed 1 s window','Dynamic inputs passed'});
fprintf(fid,'\nSaturation uses any axis at or above u_max. Metrics uses the strict u_max + 1e-10 criterion. The channel diagnostic tests any Gamma h below delta. Duplicate times retain their last value and fractions use left endpoints. Passed checks formula errors below 1e-12 and variability on each axis. Bounds and peak density are reported separately.\n\n');
fprintf(fid,'# Experiment settings\n\n');
fprintf(fid,'Experiment directory: %s\n\n',P.experiment_name);
fprintf(fid,'Start time: %s\n\n',P.experiment_time);
fprintf(fid,'Simulation time: %.3f s.\n\n',R.ElapsedSeconds);
C=P.TTC;
fprintf(fid,'## 1. Network topology\n\n');
write_matrix_md(fid,'P.A',P.A); write_matrix_md(fid,'P.B',P.B); write_row_md(fid,'P.d',P.d);
fprintf(fid,'\n## 2. TTC controller parameters\n\n');
write_scalar_md(fid,'P.TTC.r_c',C.r_c,'Composite error coefficient');
write_row_md(fid,'P.TTC.alpha_c',C.alpha_c);
write_scalar_md(fid,'P.TTC.k0',C.k0,'Robust gain parameter');
write_row_md(fid,'P.TTC.k_1c',C.k_1c); write_row_md(fid,'P.TTC.k_2c',C.k_2c);
write_scalar_md(fid,'P.TTC.f_c_Hz',C.f_c_Hz,'Control frequency in Hz, independent of solver step');
write_scalar_md(fid,'P.TTC.T_c_s',C.T_c_s,'Control period in s');
fprintf(fid,'\n## 3. Reference trigger settings (inactive in Case 1)\n\n');
for name={'delta','epsilon','beta1','beta2','gamma','chi0'}
    write_row_md(fid,['P.TTC.' name{1}],C.(name{1}));
end
fprintf(fid,'\n## 4. Input saturation\n\n');
write_scalar_md(fid,'P.u_max',P.u_max,'Per-axis torque limit in N m');
fprintf(fid,'\n## 5. Spacecraft inertia\n\n');
for i=1:N
    fprintf(fid,'### F%d\n\n',i);
    for name={'J','Delta_J','J_actual'}
        value=P.(name{1});
        write_matrix_md(fid,sprintf('P.%s(:,:,%d)',name{1},i),value(:,:,i));
    end
end
fprintf(fid,'## 6. Actuator effectiveness\n\n');
write_matrix_md(fid,'P.Gamma',P.Gamma);
fprintf(fid,'## 7. Actuator bias fault\n\n');
for name={'U_b0','U_ba','nu_b','phi_b'}
    write_matrix_md(fid,['P.' name{1}],P.(name{1}));
end
fprintf(fid,'## 8. Lumped disturbance torque\n\n');
for name={'D_0_dist','D_a_dist','nu_d','phi_d'}
    write_matrix_md(fid,['P.' name{1}],P.(name{1}));
end
fprintf(fid,'## 9. Leader reference\n\n');
for name={'leader_offset','leader_amp','leader_freq','leader_phase','sigma_d','omega_d'}
    write_vector_md(fid,['P.' name{1}],P.(name{1}));
end
fprintf(fid,'\nP.sigma_d and P.omega_d are initial values. Tracking plots and errors use the time-varying reference log.\n\n');
fprintf(fid,'## 10. Initial states of the four followers\n\n');
write_matrix_md(fid,'P.Sigma_0',P.Sigma_0); write_matrix_md(fid,'P.Omega_0',P.Omega_0);
fprintf(fid,'## 11. Solver settings\n\n');
fprintf(fid,'Solver: %s (%s), zero crossing: %s, algorithm: %s.\n\n',solver,solverType,zeroControl,zeroAlgorithm);
write_scalar_md(fid,'P.stop_time',P.stop_time,'Duration (s)');
write_scalar_md(fid,'P.max_step',P.max_step,'Maximum step (s)');
write_scalar_md(fid,'P.rel_tol',P.rel_tol,'Relative tolerance');
write_scalar_md(fid,'P.abs_tol',P.abs_tol,'Absolute tolerance');
fprintf(fid,'\n## 12. Derived quantities\n\n');
write_row_md(fid,'P.d',P.d); write_row_md(fid,'P.TTC.k_1c',C.k_1c); write_row_md(fid,'P.TTC.k_2c',C.k_2c);
fprintf(fid,'\nInitial packet comparison_hold0 dimensions: %d by %d. All 23 entries retain their positions. The packet updates only on the common grid.\n\n',size(P.comparison_hold0,1),size(P.comparison_hold0,2));
fprintf(fid,'Finite-horizon tests cannot establish stability or exclude Zeno behavior. Ju1 and Ju2 are integrals of saturated torque measures and cannot determine propellant or electrical energy consumption.\n');
end


function write_tail_mean_error_md(fid,T,mean_recorded_length)

fprintf(fid,'\n## Three-axis mean absolute tracking errors over the final %.6g s\n\n', ...
    mean_recorded_length);

fprintf(fid,[ ...
    'Take absolute errors relative to the leader for each axis, ', ...
    'average in physical time over the final %.6g s, then average across the three axes. ', ...
    'These values are for comparison and do not enter pass/fail checks.\n\n'], ...
    mean_recorded_length);

write_node_table_md(fid,T,{ ...
    'Three-axis MRP MAE', ...
    'Three-axis angular velocity MAE (rad/s)'});
end


function write_node_table_md(fid,T,labels)
assert(width(T)==numel(labels),'Metric labels and data columns differ in length.');
fprintf(fid,'| Metric |');
for i=1:height(T), fprintf(fid,' %s |',T.Properties.RowNames{i}); end
fprintf(fid,'\n|---|');
for i=1:height(T), fprintf(fid,'---:|'); end
fprintf(fid,'\n');
for j=1:width(T)
    fprintf(fid,'| %s |',labels{j});
    fprintf(fid,' %.7g |',T{:,j});
    fprintf(fid,'\n');
end
end


function report = dynamic_output_diagnostics(out,P,destination)
N=size(P.A,1); values=zeros(N,9);
for i=1:N
    prefix=sprintf('F%d_',i);
    [t,u_b_i]=get_signal(out,[prefix 'u_b']);
    [td,dist]=get_signal(out,[prefix 'rho']);
    eb=P.U_b0(:,i).'+P.U_ba(:,i).'.*sin(t*P.nu_b(:,i).'+P.phi_b(:,i).');
    ed=P.D_0_dist(:,i).'+P.D_a_dist(:,i).'.*sin(td*P.nu_d(:,i).'+P.phi_d(:,i).');
    biasError=max(abs(u_b_i-eb),[],'all'); distError=max(abs(dist-ed),[],'all');
    biasSpan=min(max(u_b_i,[],1)-min(u_b_i,[],1));
    distSpan=min(max(dist,[],1)-min(dist,[],1));
    [tu,u_i]=get_signal(out,[prefix 'u']);
    [th,h]=get_signal(out,[prefix 'h']);
    assert(isequal(tu,th),'Control and saturation logs have different time grids.');
    [tu,ix]=unique(tu,'last'); u_i=u_i(ix,:); h=h(ix,:);
    dt=diff(tu); duration=tu(end)-tu(1);
    assert(duration>0,'Dynamic input diagnostics require positive duration.');
    saturated=any(abs(u_i(1:end-1,:))>=P.u_max,2);
    below=any(P.Gamma(:,i).'.*h(1:end-1,:)<P.TTC.delta(i),2);
    [~,held]=get_signal(out,[prefix 'held']);
    times=unique(held(held(:,10)>0,10)); intervals=diff([0;times]);
    peak=0; left=1;
    for right=1:numel(times)
        while times(right)-times(left)>1, left=left+1; end
        peak=max(peak,right-left+1);
    end
    passed=all(isfinite([u_b_i(:);dist(:);u_i(:);h(:)])) ...
        && biasError<1e-12 && distError<1e-12 && biasSpan>0 && distSpan>0;
    values(i,:)=[biasError distError biasSpan distSpan sum(dt.*saturated)/duration ...
        sum(dt.*below)/duration sum(intervals<1e-3) peak passed];
end
report=array2table(values,'VariableNames',{'BiasFormulaError','DisturbanceFormulaError', ...
    'MinAxisBiasRange','MinAxisDisturbanceRange','SaturatedTimeFraction', ...
    'BelowEffectiveChannelTimeFraction','IntervalsBelow1ms','PeakEventsIn1s','Passed'}, ...
    'RowNames',cellstr(compose('F%d',1:N)));
writetable(report,fullfile(destination,'dynamic_inputs_and_event_density.csv'),'WriteRowNames',true);
end


function destination = make_unique_result_folder(resultsRoot,label)
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss'));
base=fullfile(resultsRoot,sprintf('%s_%s',sanitize_label(label),stamp));
destination=base;
k=1;
while exist(destination,'dir')
    destination=sprintf('%s_%02d',base,k); k=k+1;
end
end


function label = sanitize_label(label)
label=regexprep(char(label),'[^A-Za-z0-9_\-]+','_');
if isempty(label), label='TTC'; end
end


function [sigma_i,omega_i] = reference_state_local(t,P)
[sigma_i,omega_i,~,~]=reference_analytic_local(t,P);
end


function [sigma_i,omega_i,dsigma,domega] = reference_analytic_local(t,P)
A=P.leader_amp; w=P.leader_freq; ph=P.leader_phase;
sigma_i=P.leader_offset+[A(1)*sin(w(1)*t+ph(1));A(2)*cos(w(2)*t+ph(2));A(3)*sin(w(3)*t+ph(3))];
dsigma=[A(1)*w(1)*cos(w(1)*t+ph(1));-A(2)*w(2)*sin(w(2)*t+ph(2));A(3)*w(3)*cos(w(3)*t+ph(3))];
ddsigma=-w.^2.*(sigma_i-P.leader_offset);
S=skew_local(sigma_i); dS=skew_local(dsigma);
B=(1-sigma_i.'*sigma_i)*eye(3)+2*S+2*sigma_i*sigma_i.';
dB=-2*(sigma_i.'*dsigma)*eye(3)+2*dS+2*(dsigma*sigma_i.'+sigma_i*dsigma.');
q=1+sigma_i.'*sigma_i;
omega_i=4*B.'*dsigma/q^2;
domega=4*(dB.'*dsigma+B.'*ddsigma)/q^2-16*(sigma_i.'*dsigma)*B.'*dsigma/q^3;
end


function packet = event_packet_local(sigma_i,omega_i,neighbor,L_state,t,idx,P)
i=idx; C=P.TTC; a=sum(P.A(i,:)); b=P.B(i,i);
e_1i=a*(sigma_i-neighbor(1:3))+b*(sigma_i-L_state(1:3));
e_2i=a*(omega_i-neighbor(4:6))+b*(omega_i-L_state(4:6));
s_ck=e_2i+C.r_c*e_1i; varphi_i=1+norm(omega_i)+norm(omega_i)^2;
u_i=-C.k_1c(i)*s_ck-C.k_2c(i)*C.alpha_c(i)*varphi_i*sign(s_ck);
packet=[sigma_i;omega_i;s_ck;t;neighbor;u_i;e_1i;0];
end


function S=skew_local(x)
S=[0 -x(3) x(2);x(3) 0 -x(1);-x(2) x(1) 0];
end


function assert_model_path(model,modelFile)
loadedFile=get_param(model,'FileName');
assert(strcmpi(char(string(loadedFile)),char(string(modelFile))), ...
    'Close the copy of %s loaded from another folder.',model);
end


function restore_model_state(model,P,fields,values,dirty,wasLoaded)
if ~bdIsLoaded(model), return; end
mw=get_param(model,'ModelWorkspace'); assignin(mw,'P',P);
for k=1:numel(fields), set_param(model,fields{k},values{k}); end
set_param(model,'Dirty',dirty);
if ~wasLoaded, close_system(model,0); end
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
