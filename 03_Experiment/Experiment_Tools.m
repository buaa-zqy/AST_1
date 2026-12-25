function varargout=Experiment_Tools(action,varargin)
%EXPERIMENT_TOOLS Local experiment services. Use Experiment_Main for runs.
% Workers receive a single method and condition. Only the client writes
% checkpoints and commits validated result folders. No base workspace or
% separately installed utility scripts are required by the experiment layer.
switch action
 case 'registry', varargout{1}=mapping(varargin{1});
 case 'worker', [varargout{1:nargout}]=worker_trial(varargin{:});
 otherwise, varargout{1}=dispatch(action,varargin{1});
end
end

function reg=mapping(root)
% Each row binds a paper label, an executable model and an optional clock.
rows={'Proposed','Proposed','Proposed',[];
      'DEFTC','DEFTC','DEFTC',[];
      'AETC','AETC','AETC',[];
      'TTC_2p8Hz','TTC (2.8 Hz)','TTC',2.8;
      'TTC_0p5Hz','TTC (0.5 Hz)','TTC',.5};
for k=1:size(rows,1)
    model=rows{k,3};
    reg(k)=struct('id',rows{k,1},'display',rows{k,2},'model',model, ...
        'source',fullfile(root,model),'main',[model '_Main'], ...
        'validator',[model '_Validation_Tools'],'experiment',[model '_experiment_Tools'], ...
        'frequency',rows{k,4});
end
end

function T=audit_sources(cfg)
reg=mapping(cfg.root);
d=dir(cfg.root);d=d(~ismember({d.name},{'.','..'}));
folders=unique({reg.model});drivers={'Experiment_Main.m','Experiment_Tools.m'};
assert(isequal(sort({d(~[d.isdir]).name}),sort(drivers)) && ...
    isequal(sort({d([d.isdir]).name}),sort([folders {'results'}])), ...
    'Study:Structure','Expected four methods, two experiment files and results.');
rows=cell(18,8);n=0;
for k=1:5
    if k<=4
        m=reg(find(strcmp({reg.model},folders{k}),1));
        folder=m.source;label=m.model;
        names=sort({[m.model '.slx'],[m.main '.m'],[m.validator '.m'],[m.experiment '.m']});
        d=dir(folder);d=d(~ismember({d.name},{'.','..'}));
        % Standalone runs can leave local results and model caches.
        % Keep the strict file inventory for installation checks.
        if isfield(cfg,'action') && ~strcmp(cfg.action,'install')
            generated=([d.isdir] & ismember({d.name},{'results','slprj'})) | ...
                (~[d.isdir] & strcmp({d.name},[m.model '.slxc']));
            d=d(~generated);
        end
        assert(~any([d.isdir])&&isequal(sort({d.name}),names),'Study:MethodFiles','Check %s.',label);
    else
        folder=cfg.root;names=drivers;label='Experiment';
    end
    for j=1:numel(names)
        fn=fullfile(folder,names{j});
        [~,name,ext]=fileparts(fn);
        if strcmp(ext,'.m')
            txt=fileread(fn);
            assert(~isempty(regexp(txt,['(?m)^\s*function[^\n]*\<' name '\>'],'once')),'Wrong entry in %s.',fn);
        elseif ~isfield(cfg,'action') || ~ismember(cfg.action,{'load','replot','export'})
            assert(~bdIsLoaded(name),'Close the loaded model %s before running.',name);
        end
        n=n+1;
        rows(n,:)={label,names{j},'',file_hash(fn),false,false,'Local source at batch start',''};
    end
end
assert(n==18);
T=cell2table(rows,'VariableNames',{'Source','File','ZipFileSHA256','CurrentFileSHA256','Identical','AllowedParameterChange','Detail','ArchiveSHA256'});
end

function cfgOut=public_settings(cfg)
cfgOut=rmfield(cfg,intersect(fieldnames(cfg),{'root','work','matfile','markdown','results','output','experimentID','staging','source','resume','retry_failed','replay_id','overwrite','target','action'}));
end

function data=dispatch(action,cfg)
modes={'all','baseline','montecarlo','load','replot','export','resume','retry','pilot','replay','selftest','interface','audit_deftc','rerun_aetc','config','install'};
assert(ismember(action,modes),'Unknown experiment action %s.',action);
if strcmp(action,'config'),data=cfg;return,end
oldpath=path;oldpwd=pwd;vis=get(groot,'DefaultFigureVisible');oldrng=rng;
restore=onCleanup(@()restore_session(oldpath,oldpwd,vis,oldrng));
addpath(cfg.root,'-begin');set(groot,'DefaultFigureVisible','off');
store=fullfile(cfg.root,'results');
if ~isfolder(store),mkdir(store);end
reg=mapping(cfg.root);
cfg.action=action;
cfg.source=audit_sources(cfg);
if strcmp(action,'install'),data=cfg.source;return,end
if strcmp(action,'pilot'),cfg.mode='pilot';end
if ismember(action,{'resume','retry'})
    assert(~isempty(strtrim(cfg.work)) && isfolder(cfg.work),'Study:Batch','Specify a checkpoint folder with Batch.');
    [found,attr]=fileattrib(cfg.work);
    assert(found && isscalar(attr) && attr.directory,'Study:Batch','Select a single checkpoint folder.');
    cfg.work=attr.Name;
    assert(isfile(fullfile(cfg.work,'batch.mat')),'Study:Batch','The checkpoint folder must contain batch.mat.');
    b=load(fullfile(cfg.work,'batch.mat'),'target');
    assert(ismember(b.target,{'all','baseline','montecarlo','pilot'}),'This folder is not a simulation checkpoint.');
    if strcmp(b.target,'pilot'),cfg.mode='pilot';end
end
config=public_settings(cfg);
cfg.experimentID=hash_any(struct('settings',config,'sources',{cfg.source.CurrentFileSHA256}));
if strcmp(action,'selftest'),mc_selftest(cfg);data=cfg.experimentID;return,end
data=struct('parameters',[],'proposed',[],'comparison',[],'monteCarlo',[]);
cfg.results=store;cfg.output=fullfile(store,'4.4');
recover=ismember(action,{'resume','retry'});
if recover
    z=load(fullfile(cfg.work,'batch.mat'),'experimentID','target');
    assert(strcmp(z.experimentID,cfg.experimentID),'Study:Version','Source or configuration differs from the saved batch.');
    cfg.target=z.target;cfg.resume=true;cfg.retry_failed=strcmp(action,'retry');
    
else
    assert(isempty(cfg.work),'Batch is only used by resume and retry.');
    cfg.target=action;
    if ~strcmp(action,'load')
        cfg.work=tempname;mkdir(cfg.work);
        experimentID=cfg.experimentID;target=cfg.target;
        save(fullfile(cfg.work,'batch.mat'),'experimentID','target');
        fprintf('CHECKPOINT FOLDER %s\n',cfg.work);
    end
end
target=cfg.target;
runBase=ismember(target,{'all','baseline','load','replot','export','interface','audit_deftc','rerun_aetc'});
runMC=ismember(target,{'all','montecarlo','load','replot','export','interface','replay','pilot'});
sections={'4.1','4.2','4.3','4.4'};
if ~runBase,sections=sections(4);elseif ~runMC,sections=sections(1:3);end
publish=ismember(target,{'all','baseline','montecarlo','replot','export'});
if publish
    parent=fileparts(cfg.root);[~,name]=fileparts(cfg.root);
    if strcmp(name,'03_Experiment') && isfolder(fullfile(parent,'01_Simulation_Programs')),parent=fileparts(parent);end
    cfg.staging=tempname(parent);mkdir(cfg.staging);
    cfg.results=fullfile(cfg.staging,'results');mkdir(cfg.results);
    for k=1:numel(sections)
        section=sections{k};dst=fullfile(cfg.results,section);
        if ismember(target,{'replot','export'})
            copyfile(fullfile(store,section),dst);
        else
            mkdir(dst);
        end
    end
elseif strcmp(target,'pilot')
    cfg.results=tempname(cfg.work);mkdir(cfg.results);mkdir(fullfile(cfg.results,'4.4'));
end
cfg.output=fullfile(cfg.results,'4.4');
if runBase
    b=cfg;b.mode=target;
    if strcmp(target,'all'),b.mode='baseline';end
    if recover,b.mode='resume';end
    
    out=base_engine(b,reg);
    for f={'parameters','proposed','comparison'}
        if isfield(out,f{1}),data.(f{1})=out.(f{1});end
    end
    if ~isempty(cfg.markdown) && ~strcmp(target,'interface'),ensure_dir(cfg.markdown);base_markdown(b,out);end
    clear out b
end
if runMC
    if ismember(target,{'load','replot','export'})
        state=load_mc(cfg);
        if strcmp(target,'replot'),paper_plots(cfg);
        elseif strcmp(target,'export'),state=final_export(cfg,state);end
    else
        state=mc_engine(cfg,target);
    end
    data.monteCarlo=state;
    if ismember(target,{'interface','replay'}),return,end
    if ~isempty(cfg.markdown),ensure_dir(cfg.markdown);mc_markdown(cfg,state);end
end
if publish
    post=audit_sources(cfg);
    assert(isequal(post.CurrentFileSHA256,cfg.source.CurrentFileSHA256),'Source changed during execution.');
    commit_results(cfg,store,sections);
end
if ~isempty(cfg.matfile)
    ensure_dir(fileparts(cfg.matfile));
    save(cfg.matfile,'data','-v7.3');
end
end

function ensure_dir(d)
if ~isempty(d)&&~isfolder(d),mkdir(d);end
end

function restore_session(previous,folder,vis,oldrng)
cd(folder);path(previous);set(groot,'DefaultFigureVisible',vis);rng(oldrng);
end

function commit_results(cfg,store,sections)
% Stage only requested sections. Roll back earlier renames on any failure.
backup=fullfile(cfg.staging,'previous');mkdir(backup);
for k=1:numel(sections)
    section=sections{k}; list=dir(fullfile(cfg.results,section));
    list=list(~ismember({list.name},{'.','..'}));
    assert(~any([list.isdir]) && isequal(sort({list.name}),sort(manifest(section))), ...
        'Study:Files','Unexpected contents of section %s.',section);
end
moved=false(size(sections));saved=moved;
try
    for k=1:numel(sections)
        section=sections{k};dst=fullfile(store,section);
        if isfolder(dst)
            movefile(dst,fullfile(backup,section));saved(k)=true;
        end
        movefile(fullfile(cfg.results,section),dst);moved(k)=true;
    end
catch ex
    for k=numel(sections):-1:1
        section=sections{k};dst=fullfile(store,section);
        if moved(k),movefile(dst,fullfile(cfg.results,section));end
        if saved(k),movefile(fullfile(backup,section),dst);end
    end
    rethrow(ex)
end
if isempty(dir(fullfile(backup,'4.*')))
    rmdir(backup);
else
    movefile(backup,fullfile(cfg.work,['previous_' char(java.util.UUID.randomUUID)]));
end
rmdir(cfg.results);rmdir(cfg.staging);
end

function names=manifest(section)
switch section
 case '4.1'
  names={'Common_Environment_and_Numerics.xlsx','Table_01_Controller_and_Triggering_Parameters.xlsx','Comparison_Method_Parameters.xlsx'};
 case '4.2'
  names={'Figure_03_MRP_Attitude_Tracking_Errors.xlsx','Figure_04_Angular_Velocity_Tracking_Errors.xlsx','Figure_05_Saturated_Control_Torques.xlsx','Figure_06_Triggering_Times.xlsx','Figure_03_MRP_Attitude_Tracking_Errors.png','Figure_04_Angular_Velocity_Tracking_Errors.png','Figure_05_Saturated_Control_Torques.png','Figure_06_Triggering_Times.png'};
 case '4.3'
  names={'Figure_07_Group_MRP_Error_Norm.xlsx','Figure_08_Group_Angular_Velocity_Error_Norm.xlsx','Figure_09_Cumulative_Updates.xlsx','Table_02_Baseline_Performance.xlsx','Follower_Updates.xlsx','Figure_07_Group_MRP_Error_Norm.png','Figure_08_Group_Angular_Velocity_Error_Norm.png','Figure_09_Cumulative_Updates.png'};
 case '4.4'
  names={'Figure_10_Attitude_MAE_Box_Plots.xlsx','Figure_11_Updates_vs_Attitude_MAE.xlsx','Table_03_Monte_Carlo_Statistics.xlsx','Monte_Carlo_Trials_and_Samples.xlsx','Figure_10_Attitude_MAE_Box_Plots.png','Figure_11_Updates_vs_Attitude_MAE.png'};
 otherwise,error('Unknown section.');
end
end

function x=mc_schema(kind)
switch kind
 case 'empty_trial'
  x=struct2table(mc_schema('trial'));x=x([],:);
 case 'empty_satellite'
  x=struct2table(mc_schema('satellite'));x=x([],:);
 case 'trial'
  x=struct('ExperimentID',"",'ScenarioID',"",'Kind',"",'MethodID',"", ...
   'Status',"PENDING",'PerformanceStatus',"N/A (thresholds unset)", ...
   'ProofStatus',"NOT_CHECKED",'OriginalParameterMessage',"",'ErrorID',"",'ErrorMessage',"", ...
   'ScenarioHash',"",'AppliedPhysicalHash',"",'CaseConfigurationHash',"",'RuntimeModelPath',"",'CompletedAt',"", ...
   'Attempt',0,'RunOrdinal',0,'NumericalValid',false,'InterfaceValid',false,'PhysicalValid',true);
  names={'AttitudeMAE30','OmegaMAE30','AttitudeRMSE30','OmegaRMSE30','AttitudeMAEFull','OmegaMAEFull', ...
   'AttitudeIAENorm','OmegaIAENorm','AttitudeMaxNorm','OmegaMaxNorm','AttitudeTailP95','OmegaTailP95', ...
   'FinalAttitudeMAE','FinalOmegaMAE','MaxSatelliteAttitudeMAE30','StdSatelliteAttitudeMAE30', ...
   'TotalUpdates','Final30Updates','MeanUpdatesHz','MinSatelliteUpdates','MeanSatelliteUpdates','StdSatelliteUpdates','MaxMinUpdateRatio', ...
   'MinEventInterval','MedianSatelliteInterval','MaxTailNoUpdateGap','NearEvents10ns', ...
   'ControlEffort','CommandEffort','TailControlEffort','SatRatio','SatAnyAxisRatio','MaxActualTorque','MaxCommandTorque', ...
   'SettlingTime','PerformancePassed','OriginalParameterCheckPassed','ChannelAssumptionPassed','ProofCheckPassed', ...
   'MinZeta','MinH','MinLambda','MaxNormalizedNNState','MRPMaxAbs','WallSeconds','SimulationSeconds', ...
   'SolverEndTime','MaxStepActual','RelTolActual','AbsTolActual','FrequencyHz','ChebyshevDimension','InertiaMinEigenvalue'};
  for k=1:numel(names),x.(names{k})=NaN;end
 case 'satellite'
  x=struct('ExperimentID',"",'ScenarioID',"",'Kind',"",'MethodID',"",'Follower',"");
  fields={'AttitudeMAE30','OmegaMAE30','AttitudeRMSE30','OmegaRMSE30','Updates','TailUpdates','MinInterval','MedianInterval','MaxInterval','TailMaxGap', ...
   'SatRatio','SatAnyAxisRatio','ControlEffort','CommandEffort','TailControlEffort','MaxActualTorque','MaxCommandTorque'};
  for k=1:numel(fields),x.(fields{k})=NaN;end
 case 'metrics'
  t=mc_schema('trial'); fields=fieldnames(t); names={}; excluded={'Attempt','RunOrdinal','OriginalParameterCheckPassed','ChannelAssumptionPassed','ProofCheckPassed','MaxStepActual','RelTolActual','AbsTolActual','FrequencyHz','ChebyshevDimension'};
  for k=1:numel(fields),if isnumeric(t.(fields{k}))&&~ismember(fields{k},excluded),names{end+1}=fields{k};end,end
  x=names;
 case 'dictionary'
  x=metric_dictionary();
 otherwise,error('Unknown schema %s.',kind);
end
end

function D=metric_dictionary()
rows={
  'ExperimentID','Experiment identifier','1','SHA-256 prefix for the center, ranges, seed, sources, experiment scripts and metric definitions.';
  'ScenarioID','Paired scenario ID','1','CENTER is separate. All five methods share the same physical inputs for each random trial ID (MC000001 onward).';
  'Kind','Center baseline or random trial','1','The center baseline is excluded from the random sample.';
  'MethodID','Control method','1','Proposed, DEFTC, AETC, TTC_2p8Hz, TTC_0p5Hz';
  'Status','Numerical execution status','1','PENDING/RUNNING/NUMERICAL_FAILED/PHYSICAL_INVALID/SIMULATED_VALID/SIMULATED_BUT_UNCONVERGED';
  'PerformanceStatus','Performance threshold status','1','N/A when thresholds are unset. This does not indicate a numerical failure.';
  'ProofStatus','Proof or design status','1','Checks the design assumptions of each method separately. Numerically valid trajectories are retained after a failed check.';
  'OriginalParameterMessage','Original parameter check and measured diagnostics','1','Includes rejection reasons and PaperMatch. MC44_AUDIT reports log diagnostics in follower order F1 to F4 and axis order x, y, z.';
  'ErrorID','MATLAB exception ID','1','Blank when no exception occurred. See ProofStatus for proof checks.';
  'ErrorMessage','Error message or failure reason','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'ScenarioHash','Archived physical scenario hash','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'AppliedPhysicalHash','Hash of the physical parameters applied to the model','1','The values and hash must match the archived scenario with the same ScenarioID.';
  'CaseConfigurationHash','Hash of the TTC parameters excluding frequency and period','1','Both TTC configurations must have the same hash for each scenario.';
  'RuntimeModelPath','Relative path to the runtime model','1','Absolute paths were checked. Relative locations use model aliases in the isolated runtime directory.';
  'CompletedAt','Completion time','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'Attempt','Attempt number for this scenario and method','1','Retries and interrupted attempts increment the counter. AttemptHistory retains earlier attempts.';
  'RunOrdinal','Execution order across the experiment','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'NumericalValid','Valid numerical result for the full simulation','1','The solver reached 360 s with complete finite logs, admissible saturated torques and valid event times.';
  'InterfaceValid','Initialization and interface checks','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'PhysicalValid','Physical feasibility','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'AttitudeMAE30','MRP attitude tracking MAE over the final 30 s','1','sum_i,a integral_330^360 |epsilon_sigma_ia| dt / (12*30), dimensionless MRP component error.';
  'OmegaMAE30','Angular velocity tracking MAE over the final 30 s','rad/s','sum_i,a integral_330^360 |omega_ia-omega_d_a|dt/(12*30)';
  'AttitudeRMSE30','MRP attitude tracking RMSE over the final 30 s','1','sqrt(sum_i,a integral(epsilon_sigma^2)dt/(12*30))';
  'OmegaRMSE30','Angular velocity tracking RMSE over the final 30 s','rad/s','sqrt(sum_i,a integral(epsilon_omega^2)dt/(12*30))';
  'AttitudeMAEFull','Full-duration MRP attitude tracking MAE','1','Sum of componentwise absolute error integrals on the original time grid divided by 12T.';
  'OmegaMAEFull','Full-duration angular velocity tracking MAE','rad/s','Statistics use numerically valid samples. See the status fields for N/A values.';
  'AttitudeIAENorm','Integral of the mean MRP error norm','s','mean_i integral norm(epsilon_sigma_i)dt';
  'OmegaIAENorm','Integral of the mean angular velocity error norm','rad','Statistics use numerically valid samples. See the status fields for N/A values.';
  'AttitudeMaxNorm','Maximum MRP error norm over time and followers','1','Maximum Euclidean norm of epsilon_sigma over all followers and times.';
  'OmegaMaxNorm','Maximum angular velocity error norm over time and followers','rad/s','Statistics use numerically valid samples. See the status fields for N/A values.';
  'AttitudeTailP95','Time-weighted 95th percentile of absolute MRP errors over the final 30 s','1','Pools the 12 final-window components with trapezoidal node weights. The summary P95 is computed across trials.';
  'OmegaTailP95','Time-weighted 95th percentile of absolute angular velocity errors over the final 30 s','rad/s','Statistics use numerically valid samples. See the status fields for N/A values.';
  'FinalAttitudeMAE','Mean absolute MRP error over all 12 components at the endpoint','1','Mean of the 12 absolute MRP component errors at 360 s.';
  'FinalOmegaMAE','Mean absolute angular velocity error over all 12 components at the endpoint','rad/s','Statistics use numerically valid samples. See the status fields for N/A values.';
  'MaxSatelliteAttitudeMAE30','Maximum follower attitude MAE over the final 30 s','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'StdSatelliteAttitudeMAE30','Population standard deviation of follower attitude MAE over the final 30 s','1','Population standard deviation across four followers uses divisor 4. Across random trials, Std uses N - 1.';
  'TotalUpdates','Total updates across all followers','count','Count distinct positive timestamps in column 10 of each held log. Exclude initialization and retain all distinct resets, however close.';
  'Final30Updates','Total updates across all followers in the final 30 s','count','330<t<=360';
  'MeanUpdatesHz','Mean update frequency per follower','Hz','TotalUpdates/(4T)';
  'MinSatelliteUpdates','Minimum follower update count','count','Statistics use numerically valid samples. See the status fields for N/A values.';
  'MeanSatelliteUpdates','Mean follower update count','count','Statistics use numerically valid samples. See the status fields for N/A values.';
  'StdSatelliteUpdates','Population standard deviation of follower update counts','count','Population standard deviation across four followers uses divisor 4. Across random trials, Std uses N - 1.';
  'MaxMinUpdateRatio','Ratio of maximum to minimum follower update counts','1','N/A if the smallest count is zero.';
  'MinEventInterval','Shortest update interval across followers','s','Includes the first interval from 0 s. N/A if there are no events. Distinct times are never merged with a fixed tolerance.';
  'MedianSatelliteInterval','Median of the four follower median update intervals','s','Statistics use numerically valid samples. See the status fields for N/A values.';
  'MaxTailNoUpdateGap','Longest gap without an update across followers in the final 30 s','s','Largest difference between consecutive times in the ordered list of 330 s, events in the window and 360 s.';
  'NearEvents10ns','Number of successive update intervals shorter than 10 ns','count','Diagnostic count only. All events are retained.';
  'ControlEffort','Squared saturated torque integral','N²·m²·s','sum_i integral sum_axis u_sat^2 dt. This integral measures control effort and has units of N²·m²·s.';
  'CommandEffort','Squared control command integral','N²·m²·s','Statistics use numerically valid samples. See the status fields for N/A values.';
  'TailControlEffort','Squared saturated torque integral over the final 30 s','N²·m²·s','Statistics use numerically valid samples. See the status fields for N/A values.';
  'SatRatio','Channel saturation fraction','1','sum_i,a integral I(|u_ia| > u_max + 1e-10) dt / (12T). Section 4.3 uses the any-axis fraction.';
  'SatAnyAxisRatio','Mean any-axis saturation fraction across followers','1','mean_i integral I(max_axis |u_i|>u_max+1e-10)dt/T';
  'MaxActualTorque','Maximum absolute saturated torque','N·m','Statistics use numerically valid samples. See the status fields for N/A values.';
  'MaxCommandTorque','Maximum absolute control command','N·m','Statistics use numerically valid samples. See the status fields for N/A values.';
  'SettlingTime','Earliest time after which all specified convergence criteria remain satisfied','s','N/A for unset thresholds or failure to reach sustained convergence. A missing time is never replaced with zero.';
  'PerformancePassed','Final-window MAE threshold check','1','Checks both attitude and angular velocity. N/A if unset.';
  'OriginalParameterCheckPassed','Original parameter check','1','Conjunction of Positive flags or the Passed flag from the original parameter check. A TTC center mismatch remains 0.';
  'ChannelAssumptionPassed','Per-axis channel checks','1','Proposed uses Eq. (8) to check the actual limit, initial values, per-axis ratios, both lower bounds and the common upper bound. Blank for other methods.';
  'ProofCheckPassed','Offline proof or scenario-specific design checks','1','Proposed checks positivity, assumptions, snapshots and initial values. DEFTC checks parameter validity. AETC checks its design criteria. TTC checks trial inputs, gains, period and initial packet.';
  'MinZeta','Minimum dynamic internal variable zeta for Proposed','1','Recorded for Proposed only. N/A for the other methods.';
  'MinH','Minimum measured saturation factor h','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'MinLambda','Minimum measured channel gain lambda','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'MaxNormalizedNNState','Peak absolute normalized neural network input','1','Maximum absolute state component divided by the corresponding xmax. A value above 1 indicates an input outside the approximation domain.';
  'MRPMaxAbs','Maximum absolute MRP component over all spacecraft and times','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'WallSeconds','Wall time per method','s','Elapsed time depends on the execution environment and is unsuitable for a direct comparison of algorithm costs.';
  'SimulationSeconds','Wall time for Simulink integration','s','Statistics use numerically valid samples. See the status fields for N/A values.';
  'SolverEndTime','Final logged time','s','Statistics use numerically valid samples. See the status fields for N/A values.';
  'MaxStepActual','Actual solver maximum step','s','Statistics use numerically valid samples. See the status fields for N/A values.';
  'RelTolActual','Actual solver relative tolerance','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'AbsTolActual','Actual solver absolute tolerance','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'FrequencyHz','TTC sampling frequency','Hz','2.8 or 0.5 Hz. N/A for the other methods.';
  'ChebyshevDimension','Chebyshev feature dimension per axis','1','m = 1 + 6p. The three-axis state dimension is 3m.';
  'InertiaMinEigenvalue','Minimum eigenvalue of actual inertia across followers','kg·m²','Statistics use numerically valid samples. See the status fields for N/A values.';
  'Follower','Follower ID','1','F1, F2, F3, F4';
  'Updates','Follower updates over the full duration','count','Statistics use numerically valid samples. See the status fields for N/A values.';
  'TailUpdates','Follower updates in the final 30 s','count','330<t<=360';
  'MinInterval','Shortest follower update interval','s','Includes the interval from 0 s to the first event.';
  'MedianInterval','Median follower update interval','s','Statistics use numerically valid samples. See the status fields for N/A values.';
  'MaxInterval','Longest follower update interval','s','Includes the first interval from 0 s and excludes the gap from the final event to the endpoint.';
  'TailMaxGap','Longest follower gap without an update in the final 30 s','s','Includes the 330 s and 360 s window boundaries.';
  'Parameter','Full configuration field path','1','Fields such as center.common correspond to the main configuration.';
  'NumericValue','Numeric configuration value','1','Numeric precision is retained. Reconstruct arrays using the indices.';
  'TextValue','Configuration text or reason for an unset value','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'RowIndex','MATLAB row index','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'ColIndex','MATLAB column index','1','For 3 × 4 matrices, columns correspond to F1 to F4 and rows to x, y, z.';
  'PageIndex','MATLAB page index','1','Pages of each 3 × 3 × 4 inertia array correspond to F1 to F4.';
  'ScenarioSeed','Independent scenario seed','1','mod(seed + 104729*trialIndex, 2^32 - 1)';
  'SamplingAttempts','Sampling attempts to obtain a physically feasible scenario','1','Resample only when the physical inputs are invalid. Simulation performance never triggers resampling.';
  'Source','Archived source identifier','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'File','Relative filename mapped to the publication alias','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'ZipFileSHA256','SHA-256 of the original file in the archive','1','SHA-256 of the original source bytes associated with the relative filename.';
  'CurrentFileSHA256','SHA-256 of the persistent copy used for the archived experiment','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'ArchiveSHA256','SHA-256 of the original source archive','1','Complete source ZIP for the archived revisions of Proposed and TTC and the original DEFTC and AETC implementations.';
  'Identical','Byte equality with the original file in the archive','1','Statistics use numerically valid samples. See the status fields for N/A values.';
  'AllowedParameterChange','Permission to change the permanent source copy','1','All four files were verified byte for byte. Parameters were injected into isolated temporary copies.';
  'Detail','Audit or original validation details','1','Statistics use numerically valid samples. See the status fields for N/A values.'
};
D=cell2table(rows,'VariableNames',{'Column','Meaning','Unit','Definition'});
end

function D=summary_dictionary()
rows={
  'MainSummary','MethodID','Control method, Statistic or diagnostic','1';
  'MainSummary','N_requested','Requested random trials, excluding the center baseline','1';
  'MainSummary','N_completed','Completed random trials with valid metrics','1';
  'MainSummary','N_valid','Completed random trials with valid metrics','1';
  'MainSummary','N_numerical_failed','Numerical failures from missing logs, early termination or nonfinite data','1';
  'MainSummary','N_physical_invalid','Infeasible physical scenarios, independent of control method','1';
  'MainSummary','N_pending','Trials pending or awaiting final submission','1';
  'MainSummary','NumericalCompletionRate','Completed trials divided by requested trials','1';
  'MainSummary','AttitudeMAE30_Mean','MRP attitude tracking MAE over the final 30 s, mean','1';
  'MainSummary','AttitudeMAE30_Std','MRP attitude tracking MAE over the final 30 s, sample standard deviation','1';
  'MainSummary','AttitudeMAE30_Median','MRP attitude tracking MAE over the final 30 s, Median','1';
  'MainSummary','AttitudeMAE30_P05','MRP attitude tracking MAE over the final 30 s, 5th percentile across trials','1';
  'MainSummary','AttitudeMAE30_P95','MRP attitude tracking MAE over the final 30 s, 95th percentile across trials','1';
  'MainSummary','AttitudeMAE30_Min','MRP attitude tracking MAE over the final 30 s, minimum','1';
  'MainSummary','AttitudeMAE30_Max','MRP attitude tracking MAE over the final 30 s, maximum','1';
  'MainSummary','OmegaMAE30_Mean','Angular velocity tracking MAE over the final 30 s, mean','rad/s';
  'MainSummary','OmegaMAE30_Std','Angular velocity tracking MAE over the final 30 s, sample standard deviation','rad/s';
  'MainSummary','OmegaMAE30_Median','Angular velocity tracking MAE over the final 30 s, Median','rad/s';
  'MainSummary','OmegaMAE30_P95','Angular velocity tracking MAE over the final 30 s, 95th percentile across trials','rad/s';
  'MainSummary','TotalUpdates_Mean','Total updates across all followers, mean','count';
  'MainSummary','TotalUpdates_Std','Total updates across all followers, sample standard deviation','count';
  'MainSummary','TotalUpdates_Median','Total updates across all followers, Median','count';
  'MainSummary','TotalUpdates_P95','Total updates across all followers, 95th percentile across trials','count';
  'MainSummary','MeanUpdatesHz','Mean update frequency per follower, Statistic or diagnostic','Hz';
  'MainSummary','Final30Updates_Mean','Total updates across all followers in the final 30 s, mean','count';
  'MainSummary','ControlEffort_Mean','Squared saturated torque integral, mean','N²·m²·s';
  'MainSummary','SatRatio_Mean','Channel saturation fraction, mean','1';
  'MainSummary','ConvergenceTime_Median','Median convergence time','s';
  'MainSummary','ConvergedRate','Fraction meeting all follower error-norm thresholds. N/A if unset.','1';
  'MainSummary','PerformanceEvaluationN','Number of trials with configured performance thresholds','1';
  'MainSummary','ProofCheckFailedN','Completed trials failing a proof or design assumption','1';
  'MainSummary','OriginalParameterRejectedN','Rejections by the original parameter or reference-condition check, independent of numerical failures','1';
  'MainSummary','ChannelAssumptionFailedN','Trials violating the saturation factor or channel bounds','1';
  'MainSummary','CI95_MAE_Mean_L','Lower limit of the 95% bootstrap percentile interval for the mean','1';
  'MainSummary','CI95_MAE_Mean_U','Upper limit of the 95% bootstrap percentile interval for the mean','1';
  'MainSummary','CI_small_sample','If fewer than 30 trials are valid, intervals and tail percentiles are exploratory.','1';
  'MainSummary','PerformanceReachedRate','Fraction meeting the final-window MAE thresholds. N/A if unset.','1';
  'MetricDetails','MethodID','Control method, Statistic or diagnostic','1';
  'MetricDetails','Metric','Statistic or diagnostic','1';
  'MetricDetails','N_valid','Completed random trials with valid metrics','1';
  'MetricDetails','Mean','Arithmetic mean across valid random trials','metric unit';
  'MetricDetails','Std','Sample standard deviation across valid random trials, using divisor N - 1. N/A for N < 2.','metric unit';
  'MetricDetails','Median','Median across valid random trials','metric unit';
  'MetricDetails','P05','Type 7 percentile across random trials, P05','metric unit';
  'MetricDetails','P25','Type 7 percentile across random trials, P25','metric unit';
  'MetricDetails','P75','Type 7 percentile across random trials, P75','metric unit';
  'MetricDetails','P95','Type 7 percentile across random trials, P95','metric unit';
  'MetricDetails','Min','Statistic or diagnostic','metric unit';
  'MetricDetails','Max','Statistic or diagnostic','metric unit';
  'MetricDetails','IQR','75th minus 25th percentile across trials','metric unit';
  'MetricDetails','CI95Mean_L','Lower limit of the 95% bootstrap percentile interval for the mean','metric unit';
  'MetricDetails','CI95Mean_U','Upper limit of the 95% bootstrap percentile interval for the mean','metric unit';
  'PerSatellite','MethodID','Control method, Statistic or diagnostic','1';
  'PerSatellite','Follower','Follower ID, Statistic or diagnostic','1';
  'PerSatellite','N_valid','Completed random trials with valid metrics','1';
  'PerSatellite','AttitudeMAE30_Mean','MRP attitude tracking MAE over the final 30 s, mean','1';
  'PerSatellite','AttitudeMAE30_Median','MRP attitude tracking MAE over the final 30 s, Median','1';
  'PerSatellite','AttitudeMAE30_P95','MRP attitude tracking MAE over the final 30 s, 95th percentile across trials','1';
  'PerSatellite','OmegaMAE30_Mean','Angular velocity tracking MAE over the final 30 s, mean','rad/s';
  'PerSatellite','OmegaMAE30_Median','Angular velocity tracking MAE over the final 30 s, Median','rad/s';
  'PerSatellite','OmegaMAE30_P95','Angular velocity tracking MAE over the final 30 s, 95th percentile across trials','rad/s';
  'PerSatellite','Updates_Mean','Follower updates over the full duration, mean','count';
  'PerSatellite','Updates_Median','Follower updates over the full duration, Median','count';
  'PerSatellite','Updates_P95','Follower updates over the full duration, 95th percentile across trials','count';
  'PerSatellite','TailUpdates_Mean','Follower updates in the final 30 s, mean','count';
  'PerSatellite','TailUpdates_Median','Follower updates in the final 30 s, Median','count';
  'PerSatellite','TailUpdates_P95','Follower updates in the final 30 s, 95th percentile across trials','count';
  'PerSatellite','MinInterval_Mean','Shortest follower update interval, mean','s';
  'PerSatellite','MinInterval_Median','Shortest follower update interval, Median','s';
  'PerSatellite','MinInterval_P95','Shortest follower update interval, 95th percentile across trials','s';
  'PerSatellite','MedianInterval_Mean','Median follower update interval, mean','s';
  'PerSatellite','MedianInterval_Median','Median follower update interval, Median','s';
  'PerSatellite','MedianInterval_P95','Median follower update interval, 95th percentile across trials','s';
  'PerSatellite','MaxInterval_Mean','Longest follower update interval, mean','s';
  'PerSatellite','MaxInterval_Median','Longest follower update interval, Median','s';
  'PerSatellite','MaxInterval_P95','Longest follower update interval, 95th percentile across trials','s';
  'PerSatellite','TailMaxGap_Mean','Longest follower gap without an update in the final 30 s, mean','s';
  'PerSatellite','TailMaxGap_Median','Longest follower gap without an update in the final 30 s, Median','s';
  'PerSatellite','TailMaxGap_P95','Longest follower gap without an update in the final 30 s, 95th percentile across trials','s';
  'PerSatellite','SatRatio_Mean','Channel saturation fraction, mean','1';
  'PerSatellite','SatRatio_Median','Channel saturation fraction, Median','1';
  'PerSatellite','SatRatio_P95','Channel saturation fraction, 95th percentile across trials','1';
  'PerSatellite','ControlEffort_Mean','Squared saturated torque integral, mean','N²·m²·s';
  'PerSatellite','ControlEffort_Median','Squared saturated torque integral, Median','N²·m²·s';
  'PerSatellite','ControlEffort_P95','Squared saturated torque integral, 95th percentile across trials','N²·m²·s';
  'PairedComparison','Proposed','Statistic or diagnostic','1';
  'PairedComparison','Comparator','Statistic or diagnostic','1';
  'PairedComparison','N_requested_pairs','Statistic or diagnostic','1';
  'PairedComparison','N_common_valid','Number of trial IDs valid for both methods','1';
  'PairedComparison','ProposedFailed','Statistic or diagnostic','1';
  'PairedComparison','ComparatorFailed','Statistic or diagnostic','1';
  'PairedComparison','MAEDifferenceMean','Paired difference (Proposed minus comparator), MAEDifferenceMean','1';
  'PairedComparison','MAEDifferenceStd','Paired difference (Proposed minus comparator), MAEDifferenceStd','1';
  'PairedComparison','MAEDifferenceMedian','Paired difference (Proposed minus comparator), MAEDifferenceMedian','1';
  'PairedComparison','MAEDifferenceCI95_L','Paired difference (Proposed minus comparator), MAEDifferenceCI95_L','1';
  'PairedComparison','MAEDifferenceCI95_U','Paired difference (Proposed minus comparator), MAEDifferenceCI95_U','1';
  'PairedComparison','UpdatesDifferenceMean','Paired difference (Proposed minus comparator), UpdatesDifferenceMean','count';
  'PairedComparison','UpdatesDifferenceMedian','Paired difference (Proposed minus comparator), UpdatesDifferenceMedian','count';
  'PairedComparison','UpdatesDifferenceCI95_L','Paired difference (Proposed minus comparator), UpdatesDifferenceCI95_L','count';
  'PairedComparison','UpdatesDifferenceCI95_U','Paired difference (Proposed minus comparator), UpdatesDifferenceCI95_U','count';
  'PairedComparison','ProposedLowerMAERate','Fraction of valid pairs with lower attitude MAE for Proposed','1';
  'PairedComparison','ProposedFewerUpdatesRate','Fraction of valid pairs with fewer updates for Proposed','1';
  'PairedComparison','BothLowerRate','Fraction of valid pairs with lower MAE and fewer updates for Proposed','1';
  'FailureSummary','MethodID','Control method, Statistic or diagnostic','1';
  'FailureSummary','Requested','Requested random trials, excluding the center baseline','1';
  'FailureSummary','Attempted','Statistic or diagnostic','1';
  'FailureSummary','Valid','Completed random trials with valid metrics','1';
  'FailureSummary','PhysicalInvalid','Infeasible physical scenarios, independent of control method','1';
  'FailureSummary','NumericalFailed','Numerical failures from missing logs, early termination or nonfinite data','1';
  'FailureSummary','Pending','Trials pending or awaiting final submission','1';
  'FailureSummary','ProofRejected','Completed trials failing a proof or design assumption','1';
  'FailureSummary','OriginalParameterRejected','Rejections by the original parameter or reference-condition check, independent of numerical failures','1';
  'FailureSummary','ChannelAssumptionRejected','Trials violating the saturation factor or channel bounds','1';
  'FailureSummary','PerformanceThresholdFailed','Count missing the MAE targets. N/A for unset thresholds.','1';
  'FailureSummary','MissingLogs','Statistic or diagnostic','1';
  'FailureSummary','Unconverged','Count failing sustained convergence. N/A for unset thresholds.','1';
  'RandomRanges','Constraints','Physical and sampling constraints','1';
  'RandomRanges','N_requested','Requested random trials','count';
  'RandomRanges','StopTime','Simulation end time','s';
  'RandomRanges','TailSeconds','Duration of the final evaluation window','s';
  'RandomRanges','MaxStep','Maximum solver step','s';
  'RandomRanges','RelTol','Relative tolerance','1';
  'RandomRanges','AbsTol','Absolute tolerance','1';
  'RandomRanges','CenterReference','Location of center parameter values','1';
  'RandomRanges','Amplitude','Sampling amplitude defined by RangeMeaning','fraction or rad'
};
D=cell2table(rows,'VariableNames',{'Sheet','Column','Meaning','Unit'});
end

function D=plot_fields()
rows={
  'Valid','Finite MAE and update count available','1','Only valid points are plotted. All trial statuses are retained.';
  'BoxX','Horizontal position for the diagnostic box plot','1','Fixed equally spaced display offsets have no statistical meaning.';
  'IsOutlier','Outside the 1.5 IQR fences','1','Retain every outlier.';
  'Q1','25th percentile of attitude MAE across trials','1','Type7';
  'Median','Median attitude MAE across trials','1','Type7';
  'Q3','75th percentile of attitude MAE across trials','1','Type7';
  'IQR','Interquartile range across trials','1','Q3-Q1';
  'WhiskerLow','Lower diagnostic whisker','1','Smallest observation inside the 1.5 IQR fences';
  'WhiskerHigh','Upper diagnostic whisker','1','Largest observation inside the 1.5 IQR fences';
  'N_requested','Requested random trials','count','Excludes CENTER';
  'N_valid','Valid random trials','count','Complete 360 s simulation';
  'N_failed_or_pending','Failed or pending trials','count','N_requested-N_valid';
  'Comparator','Paired comparator','1','Matched by ScenarioID';
  'ProposedUpdates','Proposed update count','count','Sum across all four followers in the same trial';
  'ProposedMAE','Proposed attitude MAE over the final 30 s','1','Matches TrialMetrics';
  'ComparatorUpdates','Comparator update count','count','Sum across all four followers in the same trial';
  'ComparatorMAE','Comparator attitude MAE over the final 30 s','1','Matches TrialMetrics';
  'AttitudeMAE30_Mean','Mean attitude MAE across random trials','1','Complete, valid random trials only';
  'AttitudeMAE30_Median','Median attitude MAE across random trials','1','Type7';
  'TotalUpdates_Mean','Mean update count across random trials','count','Valid random trials only';
  'TotalUpdates_Median','Median update count across random trials','count','Type7';
  '<Method>_AttitudeMAE30','Method-specific attitude MAE in the wide table','1','Column prefixes are valid MATLAB names matching the associated status column.';
  '<Method>_TotalUpdates','Method-specific update count in the wide table','count','Matches TrialMetrics for the same ID';
  '<Method>_Status','Method-specific status in the wide table','1','Numeric entries for failed or pending trials remain blank.'
};
D=cell2table(rows,'VariableNames',{'Column','Meaning','Unit','Definition'});
end

function D=plot_dictionary()
D=[metric_dictionary();plot_fields()];
end

function result=mc_summarize_results(cfg,state)
T=state.Trials(state.Trials.Kind=="random",:); ids=cfg.method_ids;
metricNames=mc_schema('metrics'); main=[]; details={};failure=[];per=[];
for k=1:5
 rows=T(T.MethodID==string(ids{k}),:);valid=rows.NumericalValid; ok=rows(valid,:);
 a=stats(ok.AttitudeMAE30,cfg,k*100);o=stats(ok.OmegaMAE30,cfg,k*100+1);u=stats(ok.TotalUpdates,cfg,k*100+2);
 requested=height(rows);completed=sum(valid);numericalFailed=sum(rows.Status=="NUMERICAL_FAILED");physicalFailed=sum(rows.Status=="PHYSICAL_INVALID");pending=sum(ismember(rows.Status,["PENDING","RUNNING"]));
 r=struct('MethodID',string(ids{k}),'N_requested',requested,'N_completed',completed,'N_valid',height(ok), ...
  'N_numerical_failed',numericalFailed,'N_physical_invalid',physicalFailed,'N_pending',pending,'NumericalCompletionRate',completed/max(requested,1), ...
  'AttitudeMAE30_Mean',a(1),'AttitudeMAE30_Std',a(2),'AttitudeMAE30_Median',a(3),'AttitudeMAE30_P05',a(4),'AttitudeMAE30_P95',a(7),'AttitudeMAE30_Min',a(8),'AttitudeMAE30_Max',a(9), ...
  'OmegaMAE30_Mean',o(1),'OmegaMAE30_Std',o(2),'OmegaMAE30_Median',o(3),'OmegaMAE30_P95',o(7), ...
  'TotalUpdates_Mean',u(1),'TotalUpdates_Std',u(2),'TotalUpdates_Median',u(3),'TotalUpdates_P95',u(7), ...
  'MeanUpdatesHz',mean_safe(ok.MeanUpdatesHz),'Final30Updates_Mean',mean_safe(ok.Final30Updates), ...
  'ControlEffort_Mean',mean_safe(ok.ControlEffort),'SatRatio_Mean',mean_safe(ok.SatRatio), ...
  'ConvergenceTime_Median',median_safe(ok.SettlingTime),'ConvergedRate',NaN,'PerformanceEvaluationN',sum(isfinite(ok.PerformancePassed)), ...
  'ProofCheckFailedN',sum(ok.ProofCheckPassed==0),'OriginalParameterRejectedN',sum(ok.OriginalParameterCheckPassed==0), ...
  'ChannelAssumptionFailedN',sum(ok.ChannelAssumptionPassed==0),'CI95_MAE_Mean_L',a(11),'CI95_MAE_Mean_U',a(12), ...
  'CI_small_sample',height(ok)<30);
 if ~isempty(cfg.settle_sigma)&&~isempty(cfg.settle_omega),r.ConvergedRate=sum(isfinite(ok.SettlingTime))/max(height(ok),1);end
 if ~isempty(cfg.max_mae_sigma)&&~isempty(cfg.max_mae_omega),r.PerformanceReachedRate=mean_safe(ok.PerformancePassed);else,r.PerformanceReachedRate=NaN;end
 if isempty(main),main=r;else,main(end+1)=r;end
 for j=1:numel(metricNames)
  field=metricNames{j};v=ok.(field);z=stats(v,cfg,k*1000+j);
  details(end+1,:)=[{ids{k},field},num2cell([sum(isfinite(v)) z])]; %#ok<AGROW>
 end
 f=struct('MethodID',string(ids{k}),'Requested',requested,'Attempted',sum(rows.Attempt>0),'Valid',height(ok),'PhysicalInvalid',physicalFailed, ...
  'NumericalFailed',numericalFailed,'Pending',pending,'ProofRejected',sum(ok.ProofCheckPassed==0),'OriginalParameterRejected',sum(ok.OriginalParameterCheckPassed==0), ...
  'ChannelAssumptionRejected',sum(ok.ChannelAssumptionPassed==0),'PerformanceThresholdFailed',sum(ok.PerformancePassed==0),'MissingLogs',sum(contains(rows.ErrorID,"MissingLog")), ...
  'Unconverged',NaN);
 if ~isempty(cfg.settle_sigma)&&~isempty(cfg.settle_omega),f.Unconverged=sum(valid&~isfinite(rows.SettlingTime));end
 if isempty(cfg.max_mae_sigma)||isempty(cfg.max_mae_omega),f.PerformanceThresholdFailed=NaN;end
 if isempty(failure),failure=f;else,failure(end+1)=f;end
 sat=state.Satellites(state.Satellites.Kind=="random"&state.Satellites.MethodID==string(ids{k}),:);
 sat=sat(ismember(sat.ScenarioID,ok.ScenarioID),:);
 for sc=2:5
  follower="F"+string(sc-1);
  ss=sat(sat.Follower==follower,:);rsc=struct('MethodID',string(ids{k}),'Follower',follower,'N_valid',height(ss));
  for key={'AttitudeMAE30','OmegaMAE30','Updates','TailUpdates','MinInterval','MedianInterval','MaxInterval','TailMaxGap','SatRatio','ControlEffort'}
   z=stats(ss.(key{1}),cfg,k*100+sc);rsc.([key{1} '_Mean'])=z(1);rsc.([key{1} '_Median'])=z(3);rsc.([key{1} '_P95'])=z(7);
  end
  if isempty(per),per=rsc;else,per(end+1)=rsc;end
 end
end
paired=[];pro=T(T.MethodID=="Proposed",:);
for k=2:5
 b=T(T.MethodID==string(ids{k}),:);[shared,ia,ib]=intersect(pro.ScenarioID,b.ScenarioID,'stable');valid=pro.NumericalValid(ia)&b.NumericalValid(ib);
 aa=pro(ia(valid),:);bb=b(ib(valid),:);d=aa.AttitudeMAE30-bb.AttitudeMAE30;du=aa.TotalUpdates-bb.TotalUpdates;z=stats(d,cfg,7000+k);uz=stats(du,cfg,8000+k);
 pr=struct('Proposed',"Proposed",'Comparator',string(ids{k}),'N_requested_pairs',numel(shared),'N_common_valid',numel(d), ...
  'ProposedFailed',sum(~pro.NumericalValid(ia)),'ComparatorFailed',sum(~b.NumericalValid(ib)), ...
  'MAEDifferenceMean',z(1),'MAEDifferenceStd',z(2),'MAEDifferenceMedian',z(3),'MAEDifferenceCI95_L',z(11),'MAEDifferenceCI95_U',z(12), ...
  'UpdatesDifferenceMean',uz(1),'UpdatesDifferenceMedian',uz(3),'UpdatesDifferenceCI95_L',uz(11),'UpdatesDifferenceCI95_U',uz(12), ...
  'ProposedLowerMAERate',mean_safe(double(d<0)),'ProposedFewerUpdatesRate',mean_safe(double(du<0)),'BothLowerRate',mean_safe(double(d<0&du<0)));
 if isempty(paired),paired=pr;else,paired(end+1)=pr;end
end
result=struct('MainSummary',struct2table(main),'MetricDetails',cell2table(details,'VariableNames', ...
 {'MethodID','Metric','N_valid','Mean','Std','Median','P05','P25','P75','P95','Min','Max','IQR','CI95Mean_L','CI95Mean_U'}), ...
 'PerSatellite',struct2table(per),'PairedComparison',struct2table(paired),'FailureSummary',struct2table(failure));
result.Dictionary=summary_dictionary();
categories={'leader','leader','leader','leader','disturbance','disturbance','umax','Gamma','bias','bias','dJ'};
fields={'leader_offset','leader_amp','leader_freq','leader_phase','D_0_dist','D_a_dist','u_max','Gamma','U_b0','U_ba','Delta_J'};
ranges=[cfg.ranges.leader.offset cfg.ranges.leader.amp cfg.ranges.leader.freq cfg.ranges.leader.phase_rad cfg.ranges.disturbance.dc cfg.ranges.disturbance.amp cfg.ranges.umax cfg.ranges.Gamma cfg.ranges.bias.dc cfg.ranges.bias.amp cfg.ranges.dJ];rr={};
for j=1:numel(fields),kind='Relative change +/-a';u='1';if strcmp(fields{j},'leader_phase'),kind='Additive phase shift +/-a';u='rad';end;rr(end+1,:)={categories{j},fields{j},ranges(j),kind,u,cfg.enable_random.(categories{j}),cfg.distribution,cfg.sampling_mode,cfg.seed,['center.common.' fields{j}]};end
result.RandomRanges=cell2table(rr,'VariableNames',{'Category','ParameterField','Amplitude','RangeMeaning','AmplitudeUnit','Enabled','Distribution','SamplingMode','Seed','CenterReference'});
result.RandomRanges.Constraints=repmat("Gamma in (0,1], positive torque limit and symmetric positive definite actual inertia. Relative zeros stay zero. No selection by performance.",11,1);
result.RandomRanges.N_requested=repmat(numel(unique(T.ScenarioID)),11,1);
result.RandomRanges.StopTime=repmat(cfg.T,11,1);result.RandomRanges.TailSeconds=repmat(cfg.tail_seconds,11,1);
result.RandomRanges.MaxStep=repmat(cfg.max_step,11,1);result.RandomRanges.RelTol=repmat(cfg.rel_tol,11,1);result.RandomRanges.AbsTol=repmat(cfg.abs_tol,11,1);
end
function z=stats(x,cfg,seedOffset)
x=x(isfinite(x));n=numel(x);if n==0,z=NaN(1,12);return,end
sd=NaN;if n>1,sd=std(x,0);end
q=mc_util('quantile',x,[.05 .25 .5 .75 .95]);ci=[NaN NaN];
if n>=2
 stream=RandStream('mt19937ar','Seed',mod(cfg.bootstrap_seed+seedOffset,2^32-1));means=mean(x(randi(stream,n,n,cfg.bootstrap_B)),1);ci=mc_util('quantile',means,[.025 .975]);
end
z=[mean(x) sd q(3) q(1) q(2) q(4) q(5) min(x) max(x) q(4)-q(2) ci];
end
function m=mean_safe(x)
x=x(isfinite(x));if isempty(x),m=NaN;else,m=mean(x);end
end
function m=median_safe(x)
x=x(isfinite(x));if isempty(x),m=NaN;else,m=median(x);end
end

function varargout=mc_util(action,varargin)
switch action
 case 'hash', varargout{1}=hash_any(varargin{1});
 case 'filehash', varargout{1}=file_hash(varargin{1});
 case 'select', x=varargin{1}; names=varargin{2}; v=struct; for k=1:numel(names), v.(names{k})=x.(names{k}); end; varargout{1}=v;
 case 'merge', varargout{1}=merge(varargin{1},varargin{2});
 case 'flatten', [varargout{1},varargout{2}]=flatten(varargin{1});
 case 'config_table', varargout{1}=config_table(varargin{1});
 case 'audit', varargout{1}=audit_sources(varargin{1});
 case 'samples', varargout{1}=check_samples(varargin{:});
 case 'mapping', varargout{1}=mapping(varargin{1});
 case 'cleanup', cleanup_dir(varargin{1});
 case 'write', write_text(varargin{1},varargin{2});
 case 'quantile', varargout{1}=quantile7(varargin{1},varargin{2});
 otherwise, error('MC:Utility','Unknown utility %s',action);
end
end
function v=merge(v,w)
for f=fieldnames(w).', n=f{1}; if isstruct(w.(n))&&isfield(v,n)&&isstruct(v.(n)), v.(n)=merge(v.(n),w.(n)); else, v.(n)=w.(n); end, end
end

function h=file_hash(f)
fid=fopen(f,'rb'); assert(fid>0); close=onCleanup(@()fclose(fid)); b=fread(fid,Inf,'*uint8'); h=digest(b);
end
function h=hash_any(x)
x=canonical(x); h=digest(unicode2native(jsonencode(x),'UTF-8'));
end
function x=canonical(x)
if isstruct(x), x=orderfields(x); for i=1:numel(x), for f=fieldnames(x).', x(i).(f{1})=canonical(x(i).(f{1})); end,end,end
end
function h=digest(b)
md=java.security.MessageDigest.getInstance('SHA-256'); md.update(uint8(b)); h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
function [T,schema]=flatten(s)
names={}; values=[]; rows={};
for f=fieldnames(s).', key=f{1}; a=s.(key); assert(isnumeric(a)||islogical(a),'Physical parameters must be numeric.'); sz=size(a); sz(end+1:3)=1;
 for k=1:numel(a), [r,c,p]=ind2sub(sz,k); name=sprintf('%s_%d_%d_%d',key,r,c,p); names{end+1}=name; values(end+1)=double(a(k)); rows(end+1,:)={name,key,r,c,p,sz(1),sz(2),sz(3),unit(key),physical_meaning(key)}; end
end
T=array2table(values,'VariableNames',names);
schema=cell2table(rows,'VariableNames',{'Column','Field','RowIndex','ColIndex','PageIndex','Size1','Size2','Size3','Unit','Meaning'});
end
function s=physical_meaning(key)
[~,s]=physical_info(key);
end
function u=unit(key)
[u,~]=physical_info(key);
end
function [u,s]=physical_info(key)
switch key
 case 'A',u='1';s='Follower adjacency matrix';
 case 'B',u='1';s='Leader pinning matrix';
 case 'J',u='kg·m²';s='Nominal inertia, pages F1 to F4';
 case 'Delta_J',u='kg·m²';s='Inertia uncertainty, pages F1 to F4';
 case 'Gamma',u='1';s='Actuator effectiveness, rows x, y, z and columns F1 to F4';
 case 'u_max',u='N·m';s='Torque magnitude limit per axis';
 case 'U_b0',u='N·m';s='Actuator bias fault offset, rows x, y, z and columns F1 to F4';
 case 'U_ba',u='N·m';s='Actuator bias fault amplitude, rows x, y, z and columns F1 to F4';
 case 'nu_b',u='rad/s';s='Actuator bias fault angular frequency';
 case 'phi_b',u='rad';s='Actuator bias fault phase';
 case 'D_0_dist',u='N·m';s='Disturbance torque offset, rows x, y, z and columns F1 to F4';
 case 'D_a_dist',u='N·m';s='Disturbance torque amplitude';
 case 'nu_d',u='rad/s';s='Disturbance torque angular frequency';
 case 'phi_d',u='rad';s='Disturbance torque phase';
 case 'leader_offset',u='1';s='Leader MRP offset, rows x, y, z';
 case 'leader_amp',u='1';s='Leader MRP sinusoidal amplitude, rows x, y, z';
 case 'leader_freq',u='rad/s';s='Leader MRP angular frequency, rows x, y, z';
 case 'leader_phase',u='rad';s='Leader MRP phase, rows x, y, z';
 case 'Sigma_0',u='1';s='Initial MRPs, rows x, y, z and columns F1 to F4';
 case 'Omega_0',u='rad/s';s='Initial angular velocity, rows x, y, z and columns F1 to F4';
 case 'stop_time',u='s';s='Simulation end time';
 case 'max_step',u='s';s='Maximum solver step';
 case 'rel_tol',u='1';s='Solver relative tolerance';
 case 'abs_tol',u='1';s='Solver absolute tolerance';
 case 'mean_recorded_length',u='s';s='Duration of the final evaluation window';
 case 'J_actual',u='kg·m²';s='Actual inertia J + Delta_J, pages F1 to F4';
 otherwise,error('Unrecognized physical field %s.',key);
end
end
function T=config_table(s)
rows=walk(s,''); T=cell2table(rows,'VariableNames',{'Parameter','NumericValue','TextValue','RowIndex','ColIndex','PageIndex'});
end
function rows=walk(s,prefix)
rows={}; for f=fieldnames(s).', key=f{1}; x=s.(key); name=key; if ~isempty(prefix),name=[prefix '.' key];end
 if isstruct(x), rows=[rows;walk(x,name)];
 elseif isnumeric(x)||islogical(x)
  if isempty(x), rows(end+1,:)={name,NaN,'N/A (unset)',0,0,0}; else, sz=size(x); sz(end+1:3)=1; for k=1:numel(x), [a,b,c]=ind2sub(sz,k); rows(end+1,:)={name,double(x(k)),'',a,b,c};end,end
 elseif iscell(x), rows(end+1,:)={name,NaN,strjoin(cellstr(string(x)),' | '),0,0,0};
 else, rows(end+1,:)={name,NaN,char(string(x)),0,0,0}; end
end
end

function cleanup_dir(p)
if ~isfolder(p), return,end
resolved=char(java.io.File(p).getCanonicalPath()); base=char(java.io.File(tempdir).getCanonicalPath());
assert(startsWith(lower(resolved),lower([base filesep]))&&numel(resolved)>numel(base)+1,'Cleanup outside temporary storage is prohibited.');
try, rmdir(resolved,'s'); catch e, warning('MC:Cleanup','Could not remove temporary directory %s. %s',resolved,e.message); end
end
function write_text(f,s)
fid=fopen(f,'w','n','UTF-8'); assert(fid>0); c=onCleanup(@()fclose(fid)); fprintf(fid,'%s',s);
end
function q=quantile7(x,p)
x=sort(x(isfinite(x))); if isempty(x),q=NaN(size(p));return,end
if numel(x)==1,q=repmat(x,size(p));return,end
q=interp1((0:numel(x)-1)/(numel(x)-1),x,p,'linear');
end

function checks=check_samples(cfg,S,T,schema,F,archive)
ids=["CENTER";compose("MC%06d",(1:30).')];n=height(T);
assert(n<=31&&isequal(size(T),[n 296])&&isequal(size(F),[n 13])&&isequal(size(schema),[290 10]));
assert(isequal(T.ScenarioID,ids(1:n))&&isequal(F.ScenarioID,T.ScenarioID)&&isequal(T.Kind,F.Kind));
assert(T.Kind(1)=="center"&&all(T.Kind(2:end)=="random")&&all(T.PhysicalValid)&&all(T.SamplingAttempts==1));
assert(isequal(T.ScenarioSeed,mod(20261017+104729*(0:n-1).',2^32-1)));
assert(isequal(string(schema.Column),string(T.Properties.VariableNames(7:end)).'));
columns=join(string(table2cell(schema)),"|",2);
assert(strcmp(digest(unicode2native(char(strjoin(columns,newline)),'UTF-8')),'dda060087c7dd36e6cd7c2f3c1343e7dc7b50adf995a7015166ccc2f7ae9e92c'),'MC:Schema','Parameter indices, units or definitions changed.');
assert(strcmp(digest(uint8(strjoin(F.Properties.VariableNames,'|'))),'94aa9738634e93bb6ecaa7a7eeb454bd7640f7b6a7f5f06427d08710798f7062'));
expected=[
 "db30f90311c7716356b911c402d081f87a2bf04fa5b843b1b852061b06480313" "35250fa2b53e0116f943450b67308996561f0b470fd94e047a4c3f15b63d8575";
 "9b69913401ced89f03d938340b6f48f3d3f3c0b0c9c34d6b087ced6c29408d01" "8aac5d6df243d03ca7ffc0fcfa5f20aa9bd9c9bb3d216c19a44669cf84785e3e";
 "f27007a9d89f8110159b5597df2749f86a4a8e5ccaecf3dd54bcc543dde41072" "201ba6d079d1a44551a0fcad0acb32260f0b7af393bc880d7d37abf18d3b9020";
 "47c6f48295155ccf189c11c5f1187fcd388bde916186b0f73387ad9f17cf0044" "2ee42a2e1a26036fa9be85d6b4f5a7094d2386eaddeca00d6b8fd8b2a231bc5e";
 "1f7067988a4906458fabd26cdc7f3cb01eb4691687ea1918e8c9c2c122f1ebe1" "a6618c11f4beb8306955231b3fbbc092a3843808546661a5e8ed6673e19471c2";
 "38e208bcde7b124bbe56b1005e7c2cc3e8f16eaabc551f52666d6609f81ac3bc" "5876368124adf377443d8d25fbb1301f74c9bf0db3755bf894536e1d82d31104";
 "cefeab75b827880c39eeb43aecee4a38f9b51a2a375afc7bfce4b1421f22786e" "5829c62c0338dfad6709efc0bcb500ec8a9b02e149ed507a7c8573d07f5fdf3e";
 "ff455de6000e794e5ac5b1ed3314e2216eeeaa066606c2a6f722d71f7c9e35f3" "c71e8268f0750c730b8da42bc84e88604184febc31ab60df65e97f16eb9844e4";
 "26083914f48d58d0daed22acfb95a422737cab6a6df67fab7cebc184f2f7cfd9" "53a1e304e0f3b225a16be3dcae8e4acb7603f9a63f6b4bcc2357ffe3642a3958";
 "97a7581cbe668502c6c8c6365e364d23acd89fcebb0aa6c0b80072ae59fe6413" "811bda7ceb0598ed79c4bed5c28a1210310266904276d3aafd048f52ed486144";
 "7dae741dc72e3b026ebbe95c99c24665892409eebc182d649e9e62412f37f791" "03808e6bccef657d91adeb2306ab644aec6ecefa02e32fa8e8787091384bb898";
 "9e27872c4a61c4ca25aaed76cae7802d8f4b02189a25a9047b074e28835bf19b" "e18caba41b9a433d6f3c4b31d114caa22db3d20e4560eae69f0338d2db469855";
 "1c333e871b2e2ec219873a71218a9100e604f906e7bc2ba36a44eeac372d5f4d" "4d924acdd853a0479cdb3c630f591809858ec4f13244d947752ea58e17167e40";
 "189fa845c5841d531cb48922edee3911addd50d5990ada7388af19e69b9f21a7" "ce368dda27f297da5470cd52e6294dd015b14a91335bf798adba7845c7aa0813";
 "05e0902f1f2c0b51c3fcc49030413fa7f098715f0a4502b0a103b4f325de94b1" "27794930cf66ffbf785159ea5510c8dcd577eb3d8c8b11a137d298afe3a350cf";
 "78d6e4dfe63ddb477145a5fc1cb91b79a25d3fe0d6902939bec6ffff733e397b" "44d708fd97a0f3d2131ec5902d31a914f86d85394ef105628fe4006c4fa1d26f";
 "90b3fc14616b379a955cb92a1c373eeff80c1d15df100fb7496e446b4e4dd206" "60ed1d840651e4b74113cd349ad54f2cc5c049b221b1493068a344ce7b7da445";
 "15783f69f35399a65d7cb083256882d501a8798d363c65672e6bba8d8e9c579c" "96f18f73032c05684bd91797bc74a5b8bf392e1fed0b8adafc01bd9a78f3eea7";
 "892bbe7d1bcb846d43139668282a1e05757c0cfd046a6d2ddbc6903db7d0609d" "feb1946725706d2f8562b9815a48942a99ffa3e158db7808c2028fb200be1957";
 "50538778c0621cf75f3e0321ad205593cebf7d5ae4b648b765e09b143f158a93" "a54555851cd986aabe889bdebce20267c828d0df52f07317e9c9df0ed7bf5d2a";
 "394b31253abdc6840c895cae375b974dfd9e1d98a05464334b70e483436e50d3" "24d7b62f3c8946f770d636f0bd6d96aa1013688c514f9cb8ed215040d879ce24";
 "ae49c06a5bacfd63bffbee7f277b1767bc2464ccb78aab71aab54a32e2a8ba8e" "b73eafa8262c04bf4d865b30108441b21e9d31f440d3d6201368bb09a4f3be04";
 "1d17707df0039c99cc00a4e99c322e9423d0574b9f9b65c4d071d57a737930d4" "ab2767fc273a8664e45418f8fce0444ad1c91dcc9f3011ec5286dedf5ccfae6e";
 "75ad915a2ae94a11502d5e3b36a90763e6c09fbf59505fd4b1e9a831cd3f73b4" "4385def0f61d3217eaa59619f6c4c3225c841b906e977e8d5ae305b192692823";
 "7273a5d8b9285037d125f3eef6eb41c6bdce771e2e70148041bc0dbeb39d3cd6" "441a0425af4887fa5639076623f1b7f7276266a5d25f66468973dfa26f8afb9e";
 "6822d3e8c1d8997536233d4c3213ef234d8f6f995fbb1679dced99c7c155842f" "e5513f9f3ea17ae6b72e1a9d00c57db0f66c1834b0894ffb5cb18c79b84193e1";
 "40bedc3681813062dd09534ab1277af32ce9120b15f297e0ab84f9787b799ce6" "47ac02d7cd781c24aa9bbea89481b6a162cbeb9de60f0bb591765cd70580f684";
 "9bc83a8fb06b2dee1af67aec7e1212c7f41bb266805b05b11ab7d50bbc13f303" "154527680efe4018add0a090879c389c728f847af05f465dd0c6b2de1685f8aa";
 "d8c03ed5eaa0eb1692a879f89817c44ac4cb9c5590246d35e74ba6256d220bcf" "bcf5d56f80afae82b29f986a5fd89053c6a8ae4ffb2fb24a13b43309ce26a895";
 "cce78fddb37ea1810c5bc43bee778d4c01672a5cffccbe1c7af75177122f42bd" "00072ce83dae979dbd903d77901a294ac04e18984d1cec3693275cd59863a65b";
 "33386e9f9d8572431a69f79a19e75b4446bb741df9693387e09aabdf3a8b7390" "e7b7cb7db2cd779e982f97bcf0421844c6ad8ead94b4afcbb5b6fe2600155d77"];
values=[T{:,7:end} F{:,3:end}];values(values==0)=0;
for k=1:n
 assert(string(scenario_hash(S(k).common))==T.ScenarioHash(k)&&T.ScenarioHash(k)==expected(k,1),'MC:ScenarioHash','%s scenario fingerprint changed',ids(k));
 assert(string(digest(typecast(values(k,:),'uint8')))==expected(k,2),'MC:Samples','%s physical values or random factors changed',ids(k));
end
if n==31
 key=digest(unicode2native(char(strjoin(T.ScenarioID+"|"+T.ScenarioHash,newline)),'UTF-8'));
 assert(strcmp(key,'b39af50f2af1e293678df3decfc5c235d4a9c65170d480071136642a99d4ee7a'));
end
if nargin<6
 detail=sprintf('%d conditions verified with 290 parameters, 11 factors, IDs, seeds, field order and scenario hashes',n);
 fprintf('SCENARIO CHECK %s\n',detail);
 checks=table("ReferenceSamples",true,string(detail),'VariableNames',{'Check','Passed','Detail'});
 return
end
args={'TextType','string','VariableNamingRule','preserve'};
R=readtable(archive,'Sheet','ScenarioParameters',args{:});
Z=readtable(archive,'Sheet','RandomFactors',args{:});
H=readtable(archive,'Sheet','Schema',args{:});
nr=height(R);if strcmp(cfg.mode,'formal'),assert(nr==31);end
assert(n<=nr && isequal(size(R),[nr 296]) && isequal(size(Z),[nr 13]) && isequal(size(H),[290 10]));
assert(isequal(R.Properties.VariableNames,T.Properties.VariableNames) && isequal(Z.Properties.VariableNames,F.Properties.VariableNames));
assert(isequal(H.Properties.VariableNames,schema.Properties.VariableNames));
for name=H.Properties.VariableNames
 key=name{1}; a=string(H.(key)); b=string(schema.(key));
 j=find(ismissing(a)|ismissing(b)|a~=b,1);
 if ~isempty(j),error('MC:Schema','Schema %s[%d] old=%s new=%s',key,j,a(j),b(j));end
end
assert(isequal(string(H.Column),string(T.Properties.VariableNames(7:end)).'));
assert(numel(unique(R.ScenarioID))==nr && numel(unique(Z.ScenarioID))==nr);
assert(isequal(string(R.ScenarioID),ids(1:nr)) && isequal(string(Z.ScenarioID),ids(1:nr)));
R=R(1:n,:);Z=Z(1:n,:);
assert(isequal(T.ScenarioID,ids(1:n)) && isequal(F.ScenarioID,ids(1:n)) && isequal(string(T.Kind),string(R.Kind)) && isequal(string(F.Kind),string(Z.Kind)));
assert(isequal(T.ScenarioSeed,double(R.ScenarioSeed)) && all(T.SamplingAttempts==1 & R.SamplingAttempts==1));
assert(all(T.PhysicalValid) && all(ismember(lower(string(R.PhysicalValid)),["true","1"])));
X=[T{:,7:end} F{:,3:end}];Y=[R{:,7:end} Z{:,3:end}];
keys=[T.Properties.VariableNames(7:end) F.Properties.VariableNames(3:end)];
[j,i]=find((~isfinite(X) | ~isfinite(Y) | abs(X-Y)>1e-13.*max(1,abs(Y))).',1);
if ~isempty(i)
 error('MC:ReferenceMismatch','%s %s [%d,%d] old=%.17g new=%.17g diff=%.5g',ids(i),keys{j},i,j,Y(i,j),X(i,j),X(i,j)-Y(i,j));
end
for name=fieldnames(S(1).common).'
 key=name{1};ix=find(string(H.Field)==key);
 sz=[H.Size1(ix(1)) H.Size2(ix(1)) H.Size3(ix(1))];
 assert(numel(ix)==prod(sz) && all(H.Size1(ix)==sz(1)&H.Size2(ix)==sz(2)&H.Size3(ix)==sz(3)));
 order=sub2ind(sz,H.RowIndex(ix),H.ColIndex(ix),H.PageIndex(ix));
 assert(isequal(sort(order(:)),(1:prod(sz)).'));
 for i=1:n
  y=zeros(sz);y(order)=Y(i,ix);x=S(i).common.(key);
  assert(isequal(size(y),size(x)) && all(abs(x-y)<=1e-13.*max(1,abs(y)),'all'),'MC:Schema','%s %s reconstruction failed',ids(i),key);
 end
end
for i=1:n
 h=string(scenario_hash(S(i).common));
 assert(h==T.ScenarioHash(i)&&h==R.ScenarioHash(i),'MC:ScenarioHash','%s old=%s new=%s',ids(i),R.ScenarioHash(i),h);
end
key=digest(unicode2native(char(strjoin(T.ScenarioID+"|"+T.ScenarioHash,newline)),'UTF-8'));
if n==31,assert(strcmp(key,'b39af50f2af1e293678df3decfc5c235d4a9c65170d480071136642a99d4ee7a'));end
detail=sprintf('%d conditions, %d physical values, %d random factors plus 11 center zeros, maximum difference %.4g, ID and hash digest %s',n,n*290,(n-1)*11,max(abs(X-Y),[],'all'),key);
fprintf('SCENARIO CHECK %s\n',detail);
checks=table("ReferenceSamples",true,string(detail),'VariableNames',{'Check','Passed','Detail'});
end
function h=scenario_hash(p)
% Canonical keys used in the original full-precision sample digest.
current={'U_b0','U_ba','nu_b','phi_b','Delta_J','J_actual','D_0_dist','D_a_dist','nu_d','phi_d','Sigma_0','Omega_0','u_max','epsilon_r','Theta_gain'};
original={'bias','bias_amp','bias_freq','bias_phase','dJ','Jactual','disturbance','disturbance_amp','disturbance_freq','disturbance_phase','sigma0','omega0','umax','eps_r','thetaH'};
q=struct;
for f=fieldnames(p).'
 n=f{1};j=find(strcmp(current,n),1);key=n;
 if ~isempty(j),key=original{j};end
 q.(key)=p.(n);
end
h=hash_any(q);
end

function [S,T,schema,F] = mc_generate_scenarios(cfg,N)
S=repmat(struct('id','','kind','','seed',0,'attempts',0,'valid',false,'common',struct,'hash',''),0,1); T=table; F=table; schema=table;
indices=1:N; if cfg.include_center_run,indices=[0 indices];end
for idx=indices
 if idx==0, seed=cfg.seed; id='CENTER'; kind='center'; else, seed=mod(double(cfg.seed)+104729*idx,2^32-1); id=sprintf('MC%06d',idx);kind='random';end
 stream=RandStream('mt19937ar','Seed',seed); p=cfg.center.common;
 p.stop_time=cfg.T;p.max_step=cfg.max_step;p.rel_tol=cfg.rel_tol;p.abs_tol=cfg.abs_tol;p.mean_recorded_length=cfg.tail_seconds;
 factors=struct; for field={'leader_offset','leader_amp','leader_freq','leader_phase','D_0_dist','D_a_dist','u_max','Gamma','U_b0','U_ba','Delta_J'}, sz=size(p.(field{1}));if strcmp(cfg.sampling_mode,'group'),sz=[1 1];end; factors.(field{1})=zeros(sz);end; tries=0;
 while true
  tries=tries+1; a=p;
  if idx>0
   a=apply(a,'leader_offset',cfg.ranges.leader.offset,'leader',false);
   a=apply(a,'leader_amp',cfg.ranges.leader.amp,'leader',false);
   a=apply(a,'leader_freq',cfg.ranges.leader.freq,'leader',false);
   a=apply(a,'leader_phase',cfg.ranges.leader.phase_rad,'leader',true);
   a=apply(a,'D_0_dist',cfg.ranges.disturbance.dc,'disturbance',false);
   a=apply(a,'D_a_dist',cfg.ranges.disturbance.amp,'disturbance',false);
   a=apply(a,'u_max',cfg.ranges.umax,'umax',false);
   a=apply(a,'Gamma',cfg.ranges.Gamma,'Gamma',false);
   a=apply(a,'U_b0',cfg.ranges.bias.dc,'bias',false);
   a=apply(a,'U_ba',cfg.ranges.bias.amp,'bias',false);
   a=apply(a,'Delta_J',cfg.ranges.dJ,'dJ',false);
   for j=1:4,a.Delta_J(:,:,j)=(a.Delta_J(:,:,j)+a.Delta_J(:,:,j).')/2;end
  end
  a.J_actual=a.J+a.Delta_J; valid=physical(a);
  if valid||tries>=100,break,end
 end
 [flat,schema]=mc_util('flatten',a); h=scenario_hash(a);
 meta=table(string(id),string(kind),seed,tries,valid,string(h),'VariableNames',{'ScenarioID','Kind','ScenarioSeed','SamplingAttempts','PhysicalValid','ScenarioHash'});
 T=[T;[meta flat]];
 [ff,~]=mc_util('flatten',factors); F=[F;[meta(:,1:2) ff]];
 S(end+1)=struct('id',id,'kind',kind,'seed',seed,'attempts',tries,'valid',valid,'common',a,'hash',h); %#ok<AGROW>
end
    function q=apply(q,key,width,category,absolute)
        assert(isscalar(width)&&isfinite(width)&&width>=0,'Ranges must be finite nonnegative scalars.');
        x=p.(key); shape=size(x); if strcmp(cfg.sampling_mode,'group'),shape=[1 1];end
        z=zeros(shape);
        if cfg.enable_random.(category)&&width>0
            if strcmp(cfg.distribution,'uniform'),z=2*rand(stream,shape)-1;
            elseif strcmp(cfg.distribution,'truncated_normal')
                z=cfg.normal_sigma*randn(stream,shape); bad=abs(z)>1;
                while any(bad,'all'),z(bad)=cfg.normal_sigma*randn(stream,nnz(bad),1);bad=abs(z)>1;end
            else,error('MC:Distribution','Unknown distribution.');end
        end
        factors.(key)=z;
        if absolute,q.(key)=x+width*z;else,q.(key)=x.*(1+width*z);end
    end
end
function valid=physical(P)
valid=all(isfinite(struct2array_numeric(P)))&&isequal(P.A,[0 1 0 0;1 0 1 0;1 1 0 0;1 0 0 0])&&isequal(P.B,diag([1 0 0 0]));
valid=valid&&isequal(size(P.Gamma),[3 4])&&all(P.Gamma(:)>0&P.Gamma(:)<=1)&&P.u_max>0&&all(P.leader_freq>0)&&all(P.leader_amp>=0)&&all(P.U_ba(:)>=0)&&all(P.D_a_dist(:)>=0);
for j=1:4, valid=valid&&norm(P.J_actual(:,:,j)-P.J_actual(:,:,j).','fro')<1e-12&&all(eig(P.J_actual(:,:,j))>0);end
end
function v=struct2array_numeric(P)
v=[];for f=fieldnames(P).',x=P.(f{1});v=[v;x(:)];end
end

function mc_selftest(cfg)
assert(ismember(cfg.mode,{'pilot','formal'})); assert(cfg.T==360&&cfg.tail_seconds==30,'Use the full 360 s and final 30 s window.');
assert(cfg.N_pilot>=1&&cfg.N_runs>=1&&cfg.seed>=0);
source=mc_util('audit',cfg); assert(height(source)==18);
map=mc_util('mapping',cfg.root);assert(isequal({map.id},cfg.method_ids));
assert(isequal([map.frequency],[2.8 .5])&&strcmp(map(2).main,'DEFTC_Main'));
[s3,t3]=mc_generate_scenarios(cfg,3); [s5,t5]=mc_generate_scenarios(cfg,5);
assert(isequal(t3,t5(1:height(t3),:)),'Sample prefix changed.');
[~,same]=mc_generate_scenarios(cfg,3);assert(isequal(t3,same),'Seed reproducibility failed.');
c=cfg;c.seed=cfg.seed+1;[~,changed]=mc_generate_scenarios(c,3);assert(~isequal(t3,changed),'The seed change had no effect.');
c=cfg;c.ranges.umax=0;[z,~]=mc_generate_scenarios(c,3);assert(all(arrayfun(@(s)s.common.u_max==cfg.center.common.u_max,z)));
c=cfg;c.center.common.leader_amp=2*cfg.center.common.leader_amp;[z,~]=mc_generate_scenarios(c,3);for k=1:numel(z),assert(all(z(k).common.leader_amp>=c.center.common.leader_amp*(1-c.ranges.leader.amp)-eps));end
c=cfg; for f=fieldnames(c.enable_random).',c.enable_random.(f{1})=false;end
[z,~]=mc_generate_scenarios(c,3);for k=2:numel(z),assert(isequal(z(k).common,z(1).common));end
groups=struct('leader',{{'leader_offset','leader_amp','leader_freq','leader_phase'}}, ...
 'disturbance',{{'D_0_dist','D_a_dist'}},'umax',{{'u_max'}}, ...
 'Gamma',{{'Gamma'}},'bias',{{'U_b0','U_ba'}},'dJ',{{'Delta_J'}});
for f=fieldnames(cfg.enable_random).'
 c=cfg;c.enable_random.(f{1})=false;[z,~]=mc_generate_scenarios(c,1);assert(z(end).valid);
 for key=groups.(f{1}),assert(isequal(z(end).common.(key{1}),cfg.center.common.(key{1})),'A disabled category changed.');end
end
c=cfg;c.ranges.leader=struct('offset',0,'amp',0,'freq',0,'phase_rad',0);c.ranges.disturbance=struct('dc',0,'amp',0);c.ranges.umax=0;c.ranges.Gamma=0;c.ranges.bias=struct('dc',0,'amp',0);c.ranges.dJ=0;
[z,~]=mc_generate_scenarios(c,3);for k=2:numel(z),assert(isequal(z(k).common,z(1).common),'Zero ranges must give the center condition.');end
for k=1:numel(s5),assert(s5(k).valid&&isequal(s5(k).common.J_actual,s5(k).common.J+s5(k).common.Delta_J));end
assert(isequal(s3(1).common.phi_b,cfg.center.common.phi_b));
before=rng; mc_generate_scenarios(cfg,3);after=rng;assert(isequal(before,after));
empty=mc_schema('empty_satellite');assert(isstring(empty.ScenarioID)&&height(empty)==0,'ID columns must retain the string type.');
N=cfg.N_runs;if strcmp(cfg.mode,'pilot'),N=cfg.N_pilot;end
[S,T,schema,F]=mc_generate_scenarios(cfg,N);
mc_util('samples',cfg,S,T,schema,F);
fprintf('SELFTEST PASSED: source18, seed, prefix3to5, zero range, disabled factors, center override, physical legality, RNG isolation.\n');
end

function state=mc_recheck_parameters(cfg,state,S)
T=state.Trials;map=mc_util('mapping',cfg.root);
for j=1:numel(S)
 t=T(T.ScenarioID==string(S(j).id),:);
 assert(isequal(t.MethodID,string(cfg.method_ids(:)))&&all(t.ScenarioHash==string(S(j).hash)));
 t=t(t.NumericalValid,:);
 assert(all(t.InterfaceValid & t.PhysicalValid & t.AppliedPhysicalHash==t.ScenarioHash));
 assert(all(ismember(t.OriginalParameterCheckPassed,[0 1]))&&all(ismember(t.ProofCheckPassed,[0 1])));
 for k=1:height(t)
  q=map(strcmp({map.id},t.MethodID(k)));
  assert(endsWith(t.RuntimeModelPath(k),[q.model '.slx']));
  if isempty(q.frequency),continue,end
  assert(t.FrequencyHz(k)==q.frequency && t.ProofCheckPassed(k)==1);
  if ~t.OriginalParameterCheckPassed(k)
   assert(t.Kind(k)=="random"&&contains(t.OriginalParameterMessage(k),"TTC:ReferenceMismatch"));
  end
 end
end
end

function [r,sat] = mc_run_single_method(cfg,S,methodIndex,r,seriesTemp)
map=mc_util('mapping',cfg.root);id=cfg.method_ids{methodIndex};q=map(strcmp({map.id},id));
assert(isscalar(q)&&strcmp(string(r.MethodID),id));oldpath=path;oldcd=pwd;isTTC=~isempty(q.frequency);
work=fullfile(seriesTemp,sprintf('%s_%s_%d',S.id,q.id,r.Attempt));
assert(~isfolder(work),'MC:Collision','Working copy exists at %s',work);
mkdir(work); m=q.model; gen=Simulink.fileGenControl('getConfig');
assert(~bdIsLoaded(m),'MC:Loaded','Close the model before starting this batch.');
runs=Simulink.sdi.getAllRunIDs;
guard=onCleanup(@()finish(oldpath,oldcd,work,m,gen,runs));
sat=mc_schema('empty_satellite');started=tic;stage='Source resolution';
try
 mc_clear_methods();
 names={q.main,q.experiment,q.validator};
 for k=1:3,copyfile(fullfile(q.source,[names{k} '.m']),work);end
 copyfile(fullfile(q.source,[m '.slx']),work);
 stage='Local parameter injection'; over=S.common;
 switch id
  case 'Proposed'
   over=mc_util('merge',over,cfg.center.proposed);
   assert(~any(isfield(over,{'D','D0','L','U','L_req','lambda_lower','lambda_upper','lambda0','rho_lambda','h_required'})));
  case 'DEFTC'
   over=mc_util('merge',over,cfg.center.DEFTC);
  case 'AETC'
   over=mc_util('merge',over,cfg.center.AETC);
   d=sum(S.common.A,2).'+diag(S.common.B).';hAETC=.12;
   over.lambda_lower=(d.*min(S.common.Gamma,[],1))*hAETC;
   over.lambda_upper=d.*max(S.common.Gamma,[],1);
  case {'TTC_2p8Hz','TTC_0p5Hz'}
   assert(strcmp(names{2},'TTC_experiment_Tools'));
   over=mc_util('merge',over,cfg.center.TTC);
   over.TTC.f_c_Hz=q.frequency;
  otherwise
   error('MC:Method','Unknown method index %d',methodIndex);
 end

 cd(work);addpath(work,'-begin');rehash;
 for k=1:3
  resolved=which(names{k},'-all');
  assert(numel(resolved)==1&&strcmpi(resolved{1},fullfile(work,[names{k} '.m']))&&strcmpi(which(names{k}),resolved{1}),'MC:Path','Unexpected function resolution for %s',names{k});
 end
 cache=fullfile(work,'cache');
 Simulink.fileGenControl('set','CacheFolder',cache,'CodeGenFolder',fullfile(cache,'codegen'),'createDir',true);
 stage='Initialization and workspace readback';actualPath=fullfile(work,[m '.slx']);
 inject=@(P)merge(P,over);
 evalc('feval(q.main,1,inject);');
 assert(strcmpi(get_param(m,'FileName'),actualPath),'MC:ModelPath','Wrong model loaded.');
 r.RuntimeModelPath=string(fullfile(sprintf('%s_%s_%d',S.id,id,r.Attempt),[m '.slx']));
 mw=get_param(m,'ModelWorkspace');P=getVariable(mw,'P');
 actual=mc_util('select',P,fieldnames(S.common));
 assert(isequaln(actual,S.common),'MC:Unfair','Physical parameters changed during initialization.');
 r.AppliedPhysicalHash=string(scenario_hash(actual));
 assert(r.AppliedPhysicalHash==r.ScenarioHash && isequal(P.J_actual,P.J+P.Delta_J));
 r.InertiaMinEigenvalue=min(arrayfun(@(j)min(eig(P.J_actual(:,:,j))),1:4));
 assert(r.InertiaMinEigenvalue>0 && all(arrayfun(@(j)issymmetric(P.J_actual(:,:,j)),1:4)));
 assert(isequal(P.d,sum(P.A,2).'+diag(P.B).') && P.N==4);
 keys={'Solver','SolverType','ZeroCrossControl','ZeroCrossAlgorithm','SignalLogging','SignalLoggingName','OutputOption','Refine'};
 wanted={'ode45','Variable-step','EnableAll','Nonadaptive','on','logsout','RefineOutputTimes','1'};
 for k=1:numel(keys)
  val=get_param(m,keys{k});assert(strcmp(val,wanted{k}),'MC:Solver','%s is %s, expected %s',keys{k},val,wanted{k});
 end
 r.MaxStepActual=str2double(get_param(m,'MaxStep'));r.RelTolActual=str2double(get_param(m,'RelTol'));r.AbsTolActual=str2double(get_param(m,'AbsTol'));
 assert(r.MaxStepActual==cfg.max_step&&r.RelTolActual==cfg.rel_tol&&r.AbsTolActual==cfg.abs_tol&&str2double(get_param(m,'StopTime'))==cfg.T);
 stage='Parameter and design checks';proof=[];parameterReport=[];rejected=false;
 if strcmp(id,'Proposed')
  designNames=fieldnames(cfg.center.proposed);
  assert(isequaln(mc_util('select',P,designNames),cfg.center.proposed),'MC:DesignChanged','Proposed design parameters changed');
  assert(P.m==1+6*P.p && isequal(P.Hhat0,zeros(3*P.m,1)));r.ChebyshevDimension=P.m;
  [parameterReport,proof]=Proposed_Validation_Tools('parameters',P);
  r.OriginalParameterCheckPassed=double(all(parameterReport.Positive));
  r.ProofCheckPassed=double(all(parameterReport.Positive)&&proof.Passed);
  assert(all(proof.Derived),'MC:Derived','Channel derivation mismatch.');
  verify_initial(P);
  evalc('structure=Proposed_Validation_Tools(''structure'',P);');assert(structure.Passed);
 elseif strcmp(id,'DEFTC')
  evalc('parameterReport=feval(q.validator,''parameters'',P);');
  r.OriginalParameterCheckPassed=double(parameterReport.Passed);
  r.ProofCheckPassed=double(parameterReport.ParameterValid);
 elseif strcmp(id,'AETC')
  assert(P.h_required==hAETC && isequal(P.lambda_lower,over.lambda_lower) && isequal(P.lambda_upper,over.lambda_upper));
  parameterReport=feval(q.validator,'parameters',P);
  r.OriginalParameterCheckPassed=double(all(parameterReport.Positive));
  r.ProofCheckPassed=r.OriginalParameterCheckPassed;
 else
  C=P.TTC;r.FrequencyHz=C.f_c_Hz;
  cp=P;cp.TTC=rmfield(C,{'f_c_Hz','T_c_s'});
  r.CaseConfigurationHash=string(mc_util('hash',cp));
   verify_ttc_design(P,cfg.center.common,q.frequency);
   assert(strcmp(P.profile,'TTC_paper')&&abs(C.T_c_s*q.frequency-1)<1e-12);
  evalc('sem=feval(q.validator,''semantics'',P);');assert(sem.Passed);
  evalc('structure=feval(q.validator,''structure'',P);');assert(structure.Passed);
  try
   evalc('parameterReport=feval(q.validator,''parameters'',P);');
   r.OriginalParameterCheckPassed=double(parameterReport.Passed);
  catch ex
   if ~strcmp(S.kind,'random') || ~strcmp(ex.identifier,'TTC:ReferenceMismatch') || isequaln(actual,cfg.center.common)
    rethrow(ex)
   end
   rejected=true;r.OriginalParameterCheckPassed=0;
   r.OriginalParameterMessage=string([ex.identifier ' ' ex.message])+" The fixed reference includes inertia, effectiveness, torque limits and environmental waveforms.";
  end
  assert(rejected||parameterReport.Passed,'MC:TTC','TTC center parameters failed');
  r.ProofCheckPassed=double(sem.Passed && structure.Passed);
 end
 if ~rejected,r.OriginalParameterMessage=string(jsonencode(parameterReport));end
 if strcmp(id,'DEFTC'),r.OriginalParameterMessage=r.OriginalParameterMessage+newline+"PaperMatch="+string(parameterReport.PaperMatch);end
 r.ProofStatus="PASSED_OR_DESIGN_PREMISES";if ~r.ProofCheckPassed,r.ProofStatus="PROOF_CHECK_FAILED";end
 r.InterfaceValid=true;
 if isfield(cfg,'audit_only') && cfg.audit_only,return,end
 short=isfield(cfg,'interface_only') && cfg.interface_only;
 stage='Simulink simulation';timer=tic;
 if short
  out=sim(m,'StopTime','0.03','ReturnWorkspaceOutputs','on');P.stop_time=.03;
 else
  out=sim(m,'ReturnWorkspaceOutputs','on');
 end
 r.SimulationSeconds=toc(timer);
 stage='Environment and interface logs';audit=verify_environment(out,P);
 if strcmp(id,'Proposed')
  stage='Proposed channels, events and snapshots';
  ch=Proposed_Validation_Tools('channel',out,P,proof);
  ev=Proposed_Validation_Tools('event',out,P);assert(all(ev.Passed),'MC:Event','Snapshot or trigger mismatch.');
  r.ChannelAssumptionPassed=double(all(ch.Passed));
  audit=proposed_logs(out,P,proof,parameterReport,ch,ev,audit);
 elseif isTTC
  stage='TTC period, topology and control law';
  if strcmp(S.kind,'center') && ~short
   evalc('ev=feval(q.validator,''event'',out,P);');assert(ev.Passed);
  end
  audit=ttc_logs(out,P,audit);
  if rejected,r.OriginalParameterMessage=r.OriginalParameterMessage+newline+"Fixed reference mismatch. The condition-specific checks passed.";end
 end
 if short,r.Status="INTERFACE_OK";return,end
 stage='Full and tail metrics';[r,sc]=mc_evaluate_metrics(out,P,cfg,r);
 if isfield(audit,'EventCount'),assert(isequal([sc.Updates],audit.EventCount),'MC:Count','Per-follower event counts disagree with logs.');end
 if isTTC
  nUpdates=1007;tail=83;if q.frequency==.5,nUpdates=179;tail=14;end
  assert(all([sc.Updates]==nUpdates)&&all([sc.TailUpdates]==tail),'MC:TTC','Terminal event count mismatch.');
 end
 r.OriginalParameterMessage=r.OriginalParameterMessage+newline+"MC44_AUDIT="+string(jsonencode(audit));
 assert(strlength(r.OriginalParameterMessage)<32000);
 sat=struct2table(sc);clear out;
 r.CompletedAt=string(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));r.WallSeconds=toc(started);
catch e
 r.Status="NUMERICAL_FAILED";r.NumericalValid=false;r.InterfaceValid=false;r.ErrorID=string(e.identifier);
 fprintf(2,'%s\n',getReport(e,'extended','hyperlinks','off'));
 r.ErrorMessage=string(stage)+". "+string(e.identifier);
 r.CompletedAt=string(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));r.WallSeconds=toc(started);
 fprintf(2,'FAILED %s %s: %s\n',S.id,q.id,r.ErrorMessage);
end
end

function mc_clear_methods()
clear Proposed_Main Proposed_Validation_Tools Proposed_experiment_Tools
clear TTC_Main TTC_Validation_Tools TTC_experiment_Tools
clear DEFTC_Main DEFTC_Validation_Tools DEFTC_experiment_Tools
clear AETC_Main AETC_Validation_Tools AETC_experiment_Tools
end
function finish(oldpath,oldcd,work,m,gen,runs)
if bdIsLoaded(m),close_system(m,0);end
Simulink.fileGenControl('setConfig','config',gen);
cd(oldcd);path(oldpath);mc_clear_methods();rehash;mc_util('cleanup',work);
ids=setdiff(Simulink.sdi.getAllRunIDs,runs);
for j=1:numel(ids)
 obj=Simulink.sdi.getRun(ids(j));
 if strcmp(obj.Model,m),Simulink.sdi.deleteRun(ids(j));end
end
end
function [sigma,omega]=reference(P,t)
a=P.leader_amp.';w=P.leader_freq.';b=t(:)*w+P.leader_phase.';
sigma=P.leader_offset.'+a.*[sin(b(:,1)) cos(b(:,2)) sin(b(:,3))];
ds=a.*w.*[cos(b(:,1)) -sin(b(:,2)) cos(b(:,3))];
s2=sum(sigma.^2,2);
omega=4*((1-s2).*ds-2*cross(sigma,ds,2)+2*sigma.*sum(sigma.*ds,2))./(1+s2).^2;
end
function verify_initial(P)
[x,w]=reference(P,0);a=sum(P.A,2);b=diag(P.B);
e_1i=P.Sigma_0.*P.d-P.Sigma_0*P.A.'-x.'*b.';
e_2i=P.Omega_0.*P.d-P.Omega_0*P.A.'-w.'*b.';
s=e_2i+P.r*e_1i;
delta=1+P.c_delta-P.c_delta*tanh(P.mu_1./(P.k_delta*vecnorm(e_1i)+vecnorm(e_2i)+P.epsilon_delta));
q=-delta.*(P.delta_1*sum(s.^2,1)+P.epsilon_t);
assert(all(a>0)&&max(abs([P.e10-e_1i;P.e20-e_2i;P.s0-s;P.q0-q]),[],'all')<1e-12,'MC:Initial','Initial conditions do not match.');
end
function verify_ttc_design(P,base,hz)
fixed={'A','B','J','nu_b','phi_b','nu_d','phi_d','Sigma_0','Omega_0',...
 'stop_time','max_step','rel_tol','abs_tol','mean_recorded_length'};
assert(isequal(mc_util('select',P,fixed),mc_util('select',base,fixed)));
C=P.TTC;
paper=struct('r_c',.6,'alpha_c',.001*ones(1,4),'delta',.3*ones(1,4),'epsilon',1e-4*ones(1,4), ...
 'beta1',5*ones(1,4),'beta2',10*ones(1,4),'gamma',.5*ones(1,4),'k0',.1,'chi0',.3*ones(1,4));
assert(isequal(mc_util('select',C,fieldnames(paper)),paper));
assert(isequal(P.d,[2 2 2 1]) && all(P.Gamma>0 & P.Gamma<=1,'all') && P.u_max>0);
assert(isequal(size(P.comparison_hold0),[23 4]) && all(isfinite(P.comparison_hold0),'all'));
assert(C.f_c_Hz==hz && C.T_c_s==1/hz);
assert(max(abs(C.k_1c-2*(C.gamma.*C.beta1+C.beta2)./P.d))<1e-12);
assert(max(abs(C.k_2c-(C.k0+1)./(P.d.*C.delta)))<1e-12);
[x,w]=reference(P,0);assert(norm([P.sigma_d-x.';P.omega_d-w.'],inf)<1e-12);
end
function x=aligned(out,name,t,width)
[tx,x]=mc_extract_signals(out,name,true);
assert(isequal(tx,t) && size(x,2)==width,'MC:Sync','%s unexpected time grid or dimension',name);
end
function a=verify_environment(out,P)
[t,l]=mc_extract_signals(out,'L_state',true);
assert(size(l,2)==6 && abs(t(end)-P.stop_time)<1e-9);
[x,w]=reference(P,t);a.LeaderError=max(abs(l-[x w]),[],'all');clear x w
a.InputError=0;a.SaturationError=0;
for i=1:4
 p=sprintf('F%d_',i);
 for f={'u_b','rho'}
  n=f{1}; x=aligned(out,[p n],t,3);
  if strcmp(n,'u_b')
    y=P.U_b0(:,i).'+P.U_ba(:,i).'.*sin(t*P.nu_b(:,i).'+P.phi_b(:,i).');
  else
    y=P.D_0_dist(:,i).'+P.D_a_dist(:,i).'.*sin(t*P.nu_d(:,i).'+P.phi_d(:,i).');
  end
  a.InputError=max(a.InputError,max(abs(x-y),[],'all'));
 end
 u=aligned(out,[p 'u'],t,3);us=aligned(out,[p 'u_sat'],t,3);
 a.SaturationError=max(a.SaturationError,max(abs(us-min(P.u_max,max(-P.u_max,u))),[],'all'));
 [th,h]=mc_extract_signals(out,[p 'held'],true);
 assert(isequal(th,t) && size(h,2)>=10 && h(1,10)==0);
 [~,s]=mc_extract_signals(out,[p 'sigma']);[~,w]=mc_extract_signals(out,[p 'omega']);
 assert(size(s,2)==3 && size(w,2)==3 && norm([s(1,:).'-P.Sigma_0(:,i);w(1,:).'-P.Omega_0(:,i)],inf)<1e-10);
end
assert(a.LeaderError<1e-8 && a.InputError<1e-10 && a.SaturationError<=1e-10,'MC:Environment','Reference, actuator bias fault, disturbance or saturation mismatch.');
end
function a=proposed_logs(out,P,proof,coef,ch,ev,a)
a.D=P.D;a.L_req=P.L_req;a.alpha=proof.alpha;a.g_snapshot=proof.g_snapshot;
a.Coefficients=coef{:,1:6};a.Positive=coef.Positive.';a.Snapshot=proof.Snapshot;
a.EventCount=ev.EventCount.';a.ResetMax=max(ev{:,{'MaxResetError','MaxSnapshotResetError','MaxPostResetError'}},[],2).';
for key=ch.Properties.VariableNames,a.(key{1})=ch.(key{1}).';end
[t,l]=mc_extract_signals(out,'L_state',true);
for i=1:4
 p=sprintf('F%d_',i);sig=@(n,w)aligned(out,[p n],t,w);
 h=sig('held',16);u=sig('u',3);lambda=sig('lambda',3);ratio=sig('h',3);
 hRef=ones(size(u));ix=abs(u)>=P.u_max;hRef(ix)=P.u_max./abs(u(ix));
 assert(ch.InitialOK(i)&&ch.SatOK(i)&&max(abs(ratio-hRef),[],'all')<=1e-10 && ...
  max(abs(lambda-hRef.*(P.d(i)*P.Gamma(:,i).')),[],'all')<=1e-10,'MC:ChannelFormula','F%d channel mismatch',i);
 [~,k]=min(lambda(:));[j,ax]=ind2sub(size(lambda),k);a.LowTime(i)=t(j);a.LowAxis(i)=ax;
 [~,k]=max(lambda(:));[j,ax]=ind2sub(size(lambda),k);a.HighTime(i)=t(j);a.HighAxis(i)=ax;
 n=sum(P.A(i,:));nb=[P.Sigma_0;P.Omega_0]*P.A(i,:).'/n;
 packet=[P.Sigma_0(:,i);P.Omega_0(:,i);P.s0(:,i);0;nb];
 q=sig('q',1);assert(max(abs(h(1,:).'-packet))<1e-10 && abs(q(1)-P.q0(i))<1e-10);
 s=sig('s',3);s_ki=sig('s_k',3);v=sig('v_hat',1);Phi_i=sig('Phi',P.m);H=sig('H_hat_vec',3*P.m);
 cmd=-P.k1(i)*s_ki-s.*(v.^2./(P.D(i)*(v.*vecnorm(s,2,2)+P.epsilon_r)));
 for ax=1:3,cmd(:,ax)=cmd(:,ax)-sum(H(:,(ax-1)*P.m+(1:P.m)).*Phi_i,2);end
 a.CommandError(i)=max(abs(u-cmd),[],'all');clear H Phi_i
 z=P.d(i)*(sig('omega',3)+P.r*sig('sigma',3))-P.B(i,i)*(l(:,4:6)+P.r*l(:,1:3));
 Y=@(x)n*(x(:,4:6)+P.r*x(:,1:3));
 a.SnapshotError(i)=max([max(abs(s-z+Y(sig('neighbor_snapshot',6))),[],'all'), ...
  max(abs(sig('event_s',3)-z+Y(sig('latest_neighbor',6))),[],'all'), ...
  max(abs(sig('e_s',3)-s+sig('sampled_s_state',3)),[],'all')]);
 assert(a.CommandError(i)<1e-9 && a.SnapshotError(i)<1e-8,'MC:Control','F%d control or snapshot mismatch',i);
end
end
function a=ttc_logs(out,P,a)
C=P.TTC;Ts=C.T_c_s;a.Period=Ts;tol=1e-8;
[t,l]=mc_extract_signals(out,'L_state',true);
for i=1:4
 p=sprintf('F%d_',i);sig=@(n,w)aligned(out,[p n],t,w);
 h=sig('held',23);x=sig('sigma',3);w=sig('omega',3);u=sig('u',3);nb=sig('latest_neighbor',6);
 n=sum(P.A(i,:));b=P.B(i,i);y=zeros(size(nb));
 for j=find(P.A(i,:)~=0)
  y=y+P.A(i,j)*aligned(out,sprintf('F%d_broadcast',j),t,6)/n;
 end
 e_1i=n*(x-nb(:,1:3))+b*(x-l(:,1:3));e_2i=n*(w-nb(:,4:6))+b*(w-l(:,4:6));
 topo=max([max(abs(nb-y),[],'all'),max(abs(sig('e_1',3)-e_1i),[],'all'),max(abs(sig('e_2',3)-e_2i),[],'all')]);
 assert(topo<tol && max(abs(h(1,:).'-P.comparison_hold0(:,i)))<tol,'MC:TTCTopology','F%d topology or initial packet mismatch',i);
 own=diff(h(:,10))>tol;k=[1;find(own)+1];times=h(k,10);
 if i==1,first=times;end
 assert(numel(times)==numel(first) && max(abs(times-first))<tol && times(1)==0 && times(end)<P.stop_time-tol);
 assert(numel(times)==ceil(P.stop_time/Ts-1e-10) && max([0;abs(diff(times)-Ts)])<tol);
 a.ClockError(i)=max(abs(times-round(times/Ts)*Ts));
 assert(a.ClockError(i)<tol && all(abs(times-t(k))<tol),'MC:TTCClock','F%d clock not aligned',i);
 assert(~any(any(abs(diff(h))>1e-10,2)&~own) && ~any(any(abs(diff(u))>1e-10,2)&~own));
 assert(max(abs(u-h(:,17:19)),[],'all')<tol && all(abs(h(:,23))<=1e-12));
 s_ki=e_2i(k,:)+C.r_c*e_1i(k,:);nw=vecnorm(w(k,:),2,2);
 v=-C.k_1c(i)*s_ki-C.k_2c(i)*C.alpha_c(i)*(1+nw+nw.^2).*sign(s_ki);
 packet=[x(k,:) w(k,:) s_ki times nb(k,:) v e_1i(k,:) zeros(numel(k),1)];
 a.PacketError(i)=max(abs(h(k,:)-packet),[],'all');a.LawError(i)=max(abs(v-h(k,17:19)),[],'all');
 assert(a.PacketError(i)<1e-6 && a.LawError(i)<1e-6 && max(abs(h(k,11:16)-nb(k,:)),[],'all')<tol);
 a.EventCount(i)=numel(times)-1;a.TopologyError(i)=topo;
end
end

function [r,sc] = mc_evaluate_metrics(out,P,cfg,r)
[tl,leader]=mc_extract_signals(out,'L_state');assert(abs(tl(end)-cfg.T)<1e-9&&size(leader,2)>=6);
sc=repmat(mc_schema('satellite'),4,1); valsA=[];valsW=[];weightsA=[];weightsW=[];
attFull=0;omFull=0;attSq=0;omSq=0;attIAE=0;omIAE=0;maxA=0;maxW=0;endA=0;endW=0;
tailA=0;tailW=0; settleBad=-Inf; minZeta=Inf;minh=Inf;minlambda=Inf; normalized=0;mrp=0;
for i=1:4
 s=struct;for key={'sigma','omega','u','u_sat','held'},n=key{1};[s.([n 'T']),s.(n)]=mc_extract_signals(out,sprintf('F%d_%s',i,n));assert(abs(s.([n 'T'])(end)-cfg.T)<1e-9);end
 assert(size(s.sigma,2)==3&&size(s.omega,2)==3&&size(s.u_sat,2)==3&&size(s.held,2)>=10);
 s.epsilon_sigma=s.sigma-interp(tl,leader(:,1:3),s.sigmaT);s.epsilon_omega=s.omega-interp(tl,leader(:,4:6),s.omegaT);
 [ta,ea]=tail(s.sigmaT,s.epsilon_sigma,cfg);[tw,ew]=tail(s.omegaT,s.epsilon_omega,cfg);
 am=sum(trapz(ta,abs(ea)))/(3*cfg.tail_seconds);wm=sum(trapz(tw,abs(ew)))/(3*cfg.tail_seconds);
 ar=sum(trapz(ta,ea.^2))/(3*cfg.tail_seconds);wr=sum(trapz(tw,ew.^2))/(3*cfg.tail_seconds);
 attFull=attFull+sum(trapz(s.sigmaT,abs(s.epsilon_sigma)))/(12*cfg.T);omFull=omFull+sum(trapz(s.omegaT,abs(s.epsilon_omega)))/(12*cfg.T);
 attSq=attSq+ar/4;omSq=omSq+wr/4;tailA=tailA+am/4;tailW=tailW+wm/4;
 na=vecnorm(s.epsilon_sigma,2,2);nw=vecnorm(s.epsilon_omega,2,2);attIAE=attIAE+trapz(s.sigmaT,na)/4;omIAE=omIAE+trapz(s.omegaT,nw)/4;
 maxA=max(maxA,max(na));maxW=max(maxW,max(nw));endA=endA+mean(abs(s.epsilon_sigma(end,:)))/4;endW=endW+mean(abs(s.epsilon_omega(end,:)))/4;
 wa=nodeweights(ta);ww=nodeweights(tw);valsA=[valsA;abs(ea(:))];weightsA=[weightsA;repmat(wa,3,1)];valsW=[valsW;abs(ew(:))];weightsW=[weightsW;repmat(ww,3,1)];
 e=s.held(:,10); assert(all(diff(e)>=0)&&all(e<=s.heldT+1e-8),'MC:EventClock','Invalid event clock.');
 e=unique(e(e>0&e<=cfg.T)); dt=diff([0;e]); last=e(e>cfg.T-cfg.tail_seconds);
 if isempty(dt),mn=NaN;md=NaN;mx=NaN;else,mn=min(dt);md=median(dt);mx=max(dt);end
 gaps=max(diff([cfg.T-cfg.tail_seconds;last;cfg.T]));
 changed=find(diff(s.held(:,10))>0)+1;
 assert(numel(changed)==numel(e),'MC:EventCount','Event timestamps disagree with the hold packet.');
 assert(max(abs(s.u_sat),[],'all')<=P.u_max+cfg.saturation_tolerance,'MC:Saturation','Saturated torque exceeds the actual limit.');
 sat=abs(s.u)>P.u_max+cfg.saturation_tolerance;
 satAxis=sum(trapz(s.uT,double(sat)))/(3*cfg.T);satAny=trapz(s.uT,double(any(sat,2)))/cfg.T;
 effort=trapz(s.u_satT,sum(s.u_sat.^2,2));cmd=trapz(s.uT,sum(s.u.^2,2));[tu,ut]=tail(s.u_satT,s.u_sat,cfg);tailEffort=trapz(tu,sum(ut.^2,2));
 q=mc_schema('satellite');for f={'ExperimentID','ScenarioID','Kind','MethodID'},q.(f{1})=r.(f{1});end
 q.Follower="F"+string(i);q.AttitudeMAE30=am;q.OmegaMAE30=wm;q.AttitudeRMSE30=sqrt(ar);q.OmegaRMSE30=sqrt(wr);q.Updates=numel(e);q.TailUpdates=numel(last);q.MinInterval=mn;q.MedianInterval=md;q.MaxInterval=mx;q.TailMaxGap=gaps;
 q.SatRatio=satAxis;q.SatAnyAxisRatio=satAny;q.ControlEffort=effort;q.CommandEffort=cmd;q.TailControlEffort=tailEffort;q.MaxActualTorque=max(abs(s.u_sat),[],'all');q.MaxCommandTorque=max(abs(s.u),[],'all');sc(i)=q;
 r.NearEvents10ns=sum_finite(r.NearEvents10ns,sum(dt<1e-8));mrp=max(mrp,max(abs(s.sigma),[],'all'));
 if ~isempty(cfg.settle_sigma)&&~isempty(cfg.settle_omega)
  tc=unique([s.sigmaT;s.omegaT]);bad=vecnorm(interp(s.sigmaT,s.epsilon_sigma,tc),2,2)>cfg.settle_sigma|vecnorm(interp(s.omegaT,s.epsilon_omega,tc),2,2)>cfg.settle_omega;
  j=find(bad,1,'last');if ~isempty(j),if j==numel(tc),settleBad=Inf;else,settleBad=max(settleBad,tc(j+1));end,end
 end
 if strcmp(r.MethodID,'Proposed')
  [~,h]=mc_extract_signals(out,sprintf('F%d_h',i));[~,la]=mc_extract_signals(out,sprintf('F%d_lambda',i));[~,zeta_i]=mc_extract_signals(out,sprintf('F%d_zeta',i));[~,delta]=mc_extract_signals(out,sprintf('F%d_delta_2',i));[~,H]=mc_extract_signals(out,sprintf('F%d_H_hat_vec',i));
  assert(size(H,2)==3*P.m&&all(zeta_i>0,'all')&&all(delta>0,'all'),'MC:AdaptiveState','Invalid neural network dimensions or nonpositive threshold.');
  minh=min(minh,min(h,[],'all'));minlambda=min(minlambda,min(la,[],'all'));minZeta=min(minZeta,min(zeta_i,[],'all'));
  tx=unique([s.sigmaT;s.omegaT]);z=[interp(s.sigmaT,s.sigma,tx) interp(s.omegaT,s.omega,tx)];normalized=max(normalized,max(abs(z)./P.xmax.',[],'all'));
 end
end
r.AttitudeMAE30=tailA;r.OmegaMAE30=tailW;r.AttitudeRMSE30=sqrt(attSq);r.OmegaRMSE30=sqrt(omSq);r.AttitudeMAEFull=attFull;r.OmegaMAEFull=omFull;
r.AttitudeIAENorm=attIAE;r.OmegaIAENorm=omIAE;r.AttitudeMaxNorm=maxA;r.OmegaMaxNorm=maxW;r.FinalAttitudeMAE=endA;r.FinalOmegaMAE=endW;
r.AttitudeTailP95=weighted_quantile(valsA,weightsA,.95);r.OmegaTailP95=weighted_quantile(valsW,weightsW,.95);
a=[sc.AttitudeMAE30];r.MaxSatelliteAttitudeMAE30=max(a);r.StdSatelliteAttitudeMAE30=std(a,1);
n=[sc.Updates];r.TotalUpdates=sum(n);r.Final30Updates=sum([sc.TailUpdates]);r.MeanUpdatesHz=sum(n)/(4*cfg.T);r.MinSatelliteUpdates=min(n);r.MeanSatelliteUpdates=mean(n);r.StdSatelliteUpdates=std(n,1);if min(n)>0,r.MaxMinUpdateRatio=max(n)/min(n);end
r.MinEventInterval=min([sc.MinInterval],[],'omitnan');r.MedianSatelliteInterval=median([sc.MedianInterval],'omitnan');r.MaxTailNoUpdateGap=max([sc.TailMaxGap]);
r.ControlEffort=sum([sc.ControlEffort]);r.CommandEffort=sum([sc.CommandEffort]);r.TailControlEffort=sum([sc.TailControlEffort]);r.SatRatio=mean([sc.SatRatio]);r.SatAnyAxisRatio=mean([sc.SatAnyAxisRatio]);r.MaxActualTorque=max([sc.MaxActualTorque]);r.MaxCommandTorque=max([sc.MaxCommandTorque]);
if ~isempty(cfg.settle_sigma)&&~isempty(cfg.settle_omega),if settleBad==-Inf,r.SettlingTime=0;elseif isfinite(settleBad),r.SettlingTime=settleBad;end,end
if r.MethodID=="Proposed",r.MinH=minh;r.MinLambda=minlambda;r.MinZeta=minZeta;r.MaxNormalizedNNState=normalized;end
r.MRPMaxAbs=mrp;r.SolverEndTime=tl(end);r.NumericalValid=true;r.Status="SIMULATED_VALID";
if ~isempty(cfg.max_mae_sigma)&&~isempty(cfg.max_mae_omega)
 r.PerformancePassed=tailA<=cfg.max_mae_sigma&&tailW<=cfg.max_mae_omega;r.PerformanceStatus="PASSED";
 if ~r.PerformancePassed,r.PerformanceStatus="FAILED_PRESET_THRESHOLD";r.Status="SIMULATED_BUT_UNCONVERGED";end
end
end
function [t,x]=tail(t0,x0,cfg)
t=unique([cfg.T-cfg.tail_seconds;t0(t0>cfg.T-cfg.tail_seconds);cfg.T]);x=interp(t0,x0,t);
end
function y=interp(t,x,q)
assert(q(1)>=t(1)-1e-9&&q(end)<=t(end)+1e-9);y=interp1(t,x,min(max(q,t(1)),t(end)),'linear');
end
function w=nodeweights(t)
d=diff(t);w=[d(1)/2;(d(1:end-1)+d(2:end))/2;d(end)/2];
end
function q=weighted_quantile(x,w,p)
[x,ix]=sort(x);w=w(ix);c=cumsum(w)/sum(w);q=x(find(c>=p,1));
end
function s=sum_finite(a,b)
if isnan(a),a=0;end;s=a+b;
end

function [t,x]=mc_extract_signals(out,name,raw)
el=out.logsout.getElement(name);assert(~isempty(el),'MC:MissingLog','Missing signal %s',name);
ts=el.Values;t=ts.Time(:);if ts.IsTimeFirst,x=reshape(ts.Data,numel(t),[]);else,x=reshape(ts.Data,[],numel(t)).';end
assert(all(isfinite(t))&&all(isfinite(x),'all'),'MC:Nonfinite','Nonfinite signal %s',name);
assert(t(1)==0&&all(diff(t)>=0),'MC:Time','Invalid time grid for %s',name);
if (nargin<3 || ~raw) && ~endsWith(name,'_held'),[t,ix]=unique(t,'last');x=x(ix,:);end
end

function state=mc_engine(cfg,action)
mc_selftest(cfg); source=mc_util('audit',cfg);
N=cfg.N_pilot;if strcmp(cfg.mode,'formal'),N=cfg.N_runs;end
[S,scenarioTable,schema,factors]=mc_generate_scenarios(cfg,N);
sampleChecks=mc_util('samples',cfg,S,scenarioTable,schema,factors);
id=cfg.experimentID;
state=struct('ExperimentID',string(id),'Config',public_settings(cfg),'Scenarios',scenarioTable,'Schema',schema,'Factors',factors,'SourceAudit',source, ...
 'Trials',mc_schema('empty_trial'),'Satellites',mc_schema('empty_satellite'), ...
 'Attempts',mc_schema('empty_trial'),'Checks',table,'CleanupStatus',"NOT_STARTED");
state.Checks=sampleChecks;fprintf('BATCH %s\n',id);
for a=1:numel(S),for m=1:5,r=mc_schema('trial');r.ExperimentID=string(id);r.ScenarioID=string(S(a).id);r.Kind=string(S(a).kind);r.MethodID=string(cfg.method_ids{m});r.ScenarioHash=string(S(a).hash);r.PhysicalValid=S(a).valid;state.Trials=[state.Trials;struct2table(r)];end,end
if cfg.resume
    checkpoint=fullfile(cfg.work,'montecarlo.mat');
    if isfile(checkpoint)
        saved=load(checkpoint,'state');saved=saved.state;
        assert(isequal(saved.ExperimentID,state.ExperimentID) && isequaln(saved.Config,state.Config) && ...
            isequal(saved.SourceAudit.CurrentFileSHA256,source.CurrentFileSHA256) && ...
            isequaln(saved.Scenarios,state.Scenarios) && isequaln(saved.Factors,state.Factors) && ...
            isequaln(saved.Schema,state.Schema),'Study:Version','Saved samples or sources differ.');
        keys={'ExperimentID','ScenarioID','Kind','MethodID','ScenarioHash'};
        assert(isequal(saved.Trials(:,keys),state.Trials(:,keys)) && ...
            all(saved.Trials.ScenarioHash(saved.Trials.NumericalValid)==saved.Trials.AppliedPhysicalHash(saved.Trials.NumericalValid)), ...
            'Checkpoint keys or physical hashes differ.');
        state=saved;
        fprintf('RESUME %d of %d complete.\n',sum(state.Trials.NumericalValid),height(state.Trials));
    else
        assert(strcmp(cfg.target,'all'),'No checkpoint exists for this experiment.');
    end
end
replay=~isempty(cfg.replay_id);
if replay,assert(any(strcmp({S.id},cfg.replay_id)),'Unknown replay ID');end
T=state.Trials;
todo=~(cfg.resume & (startsWith(T.Status,"SIMULATED") | (~cfg.retry_failed & ismember(T.Status,["NUMERICAL_FAILED","PHYSICAL_INVALID"]))));
if replay,todo=T.ScenarioID==string(cfg.replay_id);end
if any(todo)
 seriesTemp=tempname;mkdir(seriesTemp);
 guard=onCleanup(@()mc_util('cleanup',seriesTemp));
 if ~replay && ~strcmp(action,'interface'),save_checkpoint(cfg,state);end
 pool=[];
 if cfg.local_workers>=2 && license('test','Distrib_Computing_Toolbox') && isempty(gcp('nocreate'))
    if (strcmp(action,'interface') && memory_gb()>=6) || memory_gb()>=14
        try
            pool=parpool('Processes',cfg.local_workers,'AutoAddClientPath',true,'EnvironmentVariables',{'TEMP','TMP'});
        catch ex
            warning('Study:Serial','Process pool unavailable. Using serial execution. %s',ex.message);
        end
    else
        fprintf('Memory reserve active. Using serial execution.\n');
    end
 end
 poolGuard=onCleanup(@()close_pool(pool));
 if cfg.short_interface_check && any(todo & T.Kind=="center") && ~replay
  test=cfg;test.interface_only=true;
  for m=1:5
   r=table2struct(T(m,:));r.Attempt=0;
   if isempty(pool)
    q=mc_run_single_method(test,S(1),m,r,seriesTemp);
   else
    try
        q=fetchOutputs(parfeval(pool,@Experiment_Tools,1,'worker',test,S(1),m,r,seriesTemp));
    catch err
        warning('Study:Pool','Worker unavailable. Retrying serially. %s',err.message);
        close_pool(pool);pool=[];
        q=mc_run_single_method(test,S(1),m,r,seriesTemp);
    end
   end
   assert(q.Status=="INTERFACE_OK",'MC:Interface','%s short interface failure %s',q.MethodID,q.ErrorMessage);
   fprintf('INTERFACE OK %s 0.03 s\n',q.MethodID);
  end
 end
 if strcmp(action,'interface')
    fprintf('Short log checks complete. No formal rows recorded.\n');
    return
 end
 % Keep at most one paired condition in flight. Commit before each launch
 % and after each completed job. Drop the pool if memory is under pressure.
 for j=1:5:height(T)
    block=j:j+4;ids=block(todo(block));if isempty(ids),continue,end
    if ~isempty(pool) && (~isvalid(pool) || memory_gb()<8)
        fprintf('Continuing with the serial solver.\n');
        close_pool(pool);pool=[];
    end
    state=run_group(cfg,state,S,ids,seriesTemp,pool,replay);
    if replay,continue,end
    paired_check(state,block);
    verify=load(fullfile(cfg.work,'montecarlo.mat'),'state');
    assert(isequaln(verify.state.Trials(block,:),state.Trials(block,:)) && ...
        isequaln(verify.state.Satellites,state.Satellites),'Checkpoint readback mismatch.');
    assert(all(state.Trials.NumericalValid(block)),'Study:Trial','Failed condition. Use retry with this batch folder.');
    clear verify
 end
 clear poolGuard guard
  if replay
   part=state.Trials(todo,:);assert(height(part)==5&&all(part.NumericalValid),'MC:Replay','Incomplete replay.');
   disp(part(:,{'ScenarioID','MethodID','AttitudeMAE30','OmegaMAE30','TotalUpdates','ControlEffort'}));return
  end
 state.CleanupStatus="CLEANED";if isfolder(seriesTemp),state.CleanupStatus="TEMP_REMAINS";end
end
state=mc_recheck_parameters(cfg,state,S);
assert(all(state.Trials.NumericalValid),'Study:Failed','Incomplete trials. Use retry with this batch folder.');
post=mc_util('audit',cfg);assert(isequal(source.CurrentFileSHA256,post.CurrentFileSHA256),'Method sources changed during the batch.');
state.SourceAudit.Identical=strcmp(source.CurrentFileSHA256,post.CurrentFileSHA256);
state.SourceAudit.Detail(:)={'Verified against the source at the end of this batch.'};
state=final_export(cfg,state);
fprintf('MC FINISHED %s random_scenarios=%d mode=%s\n',id,N,cfg.mode);
end

function state=run_group(cfg,state,S,ids,tmp,pool,replay)
running=[];futures=[];slots=1;
if ~isempty(pool)&&isvalid(pool),slots=pool.NumWorkers;else,pool=[];end
while ~isempty(ids)||~isempty(running)
 while ~isempty(ids)&&numel(running)<slots
  row=ids(1);ids(1)=[];a=ceil(row/5);m=mod(row-1,5)+1;
  r=table2struct(state.Trials(row,:));
  if r.Attempt>0
   if r.Status=="RUNNING"
    r.ErrorID="MC:InterruptedSession";r.ErrorMessage="Uncommitted run. Replaying the same condition.";
   end
   state.Attempts=[state.Attempts;struct2table(r)];
  end
  attempt=r.Attempt+1;r=mc_schema('trial');r.ExperimentID=state.ExperimentID;
  r.ScenarioID=string(S(a).id);r.Kind=string(S(a).kind);r.MethodID=string(cfg.method_ids{m});
  r.ScenarioHash=string(S(a).hash);r.Attempt=attempt;r.RunOrdinal=max([0;state.Trials.RunOrdinal])+1;
  r.Status="RUNNING";r.PhysicalValid=S(a).valid;
  state.Trials(row,:)=struct2table(r);
  stale=state.Satellites.ScenarioID==r.ScenarioID&state.Satellites.MethodID==r.MethodID;
  state.Satellites(stale,:)=[];
  if ~replay,save_checkpoint(cfg,state);end
  fprintf('START %s %s scenario=%d/%d method=%d/5 %s\n',S(a).id,cfg.method_ids{m},a,numel(S),m,char(datetime('now')));
  running(end+1)=row; %#ok<AGROW>
  if isempty(pool)
   [r,sat]=mc_run_single_method(cfg,S(a),m,r,tmp);
  else
   f=parfeval(pool,@Experiment_Tools,2,'worker',cfg,S(a),m,r,tmp);
   if isempty(futures),futures=f;else,futures(end+1)=f;end
  end
 end
 if isempty(pool)
    k=1;
 else
    try
        [k,r,sat]=fetchNext(futures);futures(k)=[];
    catch err
        warning('Study:Pool','Worker unavailable. Resuming serially. %s',err.message);
        close_pool(pool);
        state=run_group(cfg,state,S,[running ids],tmp,[],replay);
        return
    end
 end
 row=running(k);running(k)=[];
 assert(state.Trials.ScenarioID(row)==r.ScenarioID && state.Trials.MethodID(row)==r.MethodID);
 state.Trials(row,:)=struct2table(r);
 if r.NumericalValid
  assert(height(sat)==4 && abs(r.SolverEndTime-cfg.T)<1e-9 && r.ScenarioHash==r.AppliedPhysicalHash);
  state.Satellites=[state.Satellites;sat];
 else
  fprintf(2,'FAILED %s %s %s %s\n',r.ScenarioID,r.MethodID,r.ErrorID,r.ErrorMessage);
 end
 if ~replay,save_checkpoint(cfg,state);end
 fprintf('DONE %s %s status=%s MAE=%.12g updates=%.0f proof=%g valid=%d/%.0f wall=%.2fs\n', ...
  r.ScenarioID,r.MethodID,r.Status,r.AttitudeMAE30,r.TotalUpdates,r.ProofCheckPassed,sum(state.Trials.NumericalValid),height(state.Trials),r.WallSeconds);
end
end

function paired_check(state,idx)
for j=idx(1:5:end)
 t=state.Trials(j:j+4,:);v=t.NumericalValid;
 assert(all(t.AppliedPhysicalHash(v)==t.ScenarioHash(v)) && numel(unique(t.ScenarioHash))==1);
 tt=t(ismember(t.MethodID,["TTC_2p8Hz","TTC_0p5Hz"]) & v,:);
 if height(tt)==2
  assert(tt.CaseConfigurationHash(1)==tt.CaseConfigurationHash(2));
  assert(tt.FrequencyHz(tt.MethodID=="TTC_2p8Hz")==2.8 && tt.FrequencyHz(tt.MethodID=="TTC_0p5Hz")==.5);
 end
 if t.Kind(1)=="center"
  disp(t(:,{'MethodID','TotalUpdates','Final30Updates','AttitudeMAE30','OmegaMAE30','SatAnyAxisRatio','ControlEffort','ProofCheckPassed','ChannelAssumptionPassed'}));
  if any(v & t.TotalUpdates~=[670;1974;3696;4028;716]),warning('MC:Center','Center event counts differ from Section 4.3.');end
 end
 fprintf('PAIRED SCENARIO FINISHED %s valid=%d/5\n',t.ScenarioID(1),sum(v));
end
end

function [r,sat]=worker_trial(cfg,scenario,m,r,tmp)
assert(~isempty(getCurrentTask),'MC:Worker','A dedicated process worker is required.');
[r,sat]=mc_run_single_method(cfg,scenario,m,r,tmp);
try
 Simulink.sdi.clear;
catch ex
 warning('MC:WorkerSDI','Worker cache cleanup failed. %s',ex.message);
end
end

function close_pool(pool)
if ~isempty(pool) && isvalid(pool),delete(pool);end
end

function state=final_export(cfg,state)
[~,order]=ismember(state.Satellites.ScenarioID+"|"+state.Satellites.MethodID,state.Trials.ScenarioID+"|"+state.Trials.MethodID);
assert(all(order>0));[~,ix]=sortrows([order double(extractAfter(state.Satellites.Follower,1))]);state.Satellites=state.Satellites(ix,:);
state.Summary=mc_summarize_results(cfg,state);
mc_export_tables(cfg,state,'final');mc_draw_plots(cfg,state);paper_plots(cfg);
rehash;
state.Checks=mc_validate_results(cfg,state);
mc_style_workbooks(cfg);mc_validate_results(cfg,state,'final');
check=load_mc(cfg);
assert(isequal(state.Trials.TotalUpdates,check.Trials.TotalUpdates));
state=check;
end
function T=read_archive(file,sheet,example)
opts=detectImportOptions(file,'Sheet',sheet,'VariableNamingRule','preserve');
names=fieldnames(example);
% Accept the former name only in the original trial column.
headers=string(opts.VariableNames(:));
legacy=ismember(string(sheet),["TrialMetrics","CenterBaseline","AttemptHistory"]) && ...
    numel(headers)==numel(names) && nnz(headers=="MinChi")==1 && ...
    all((headers=="MinChi")==(string(names(:))=="MinZeta"));
if legacy,headers(headers=="MinChi")="MinZeta";end
assert(isequal(headers,string(names(:))),'MC:ArchiveSchema','%s column headers differ from this batch',sheet);
fields=names(cellfun(@(n)isstring(example.(n)),names));
opts=setvartype(opts,fields,'string');
opts=setvaropts(opts,fields,'WhitespaceRule','preserve');
T=readtable(file,opts);
if legacy,T=renamevars(T,'MinChi','MinZeta');end
T=restore_table(T,example);
end
function T=restore_table(T,example)
names=fieldnames(example);if height(T)==0,T=struct2table(example);T=T([],:);return,end
for k=1:numel(names)
 n=names{k};if ~ismember(n,T.Properties.VariableNames),error('MC:ArchiveSchema','Missing column %s',n);end
 if isstring(example.(n))
  blank=false(height(T),1);if isnumeric(T.(n)),blank=isnan(T.(n));end
  T.(n)=string(T.(n));blank=blank|ismissing(T.(n));
  if ismember(n,{'ErrorID','ErrorMessage'}),blank=blank|T.(n)=="NaN";end
  T.(n)(blank)="";
 elseif islogical(example.(n)),if isnumeric(T.(n))||islogical(T.(n)),T.(n)=logical(T.(n));else,T.(n)=ismember(lower(string(T.(n))),["true","1"]);end
 else,if ~isnumeric(T.(n)),T.(n)=str2double(string(T.(n)));else,T.(n)=double(T.(n));end,end
end
T=T(:,names);
end

function save_checkpoint(cfg,state)
temp=[tempname(cfg.work) '.mat'];save(temp,'state','-v7');
atomic_move(temp,fullfile(cfg.work,'montecarlo.mat'));
end

function gb=memory_gb()
gb=inf;
if ispc
    [user,sys]=memory;
    gb=min([user.MemAvailableAllArrays,sys.PhysicalMemory.Available,sys.SystemMemory.Available])/2^30;
end
end

function mc_atomic_commit(completeXlsx,archive,~)
stage=[tempname(fileparts(archive)) '.xlsx'];copyfile(completeXlsx,stage,'f');
atomic_move(stage,archive);
end
function atomic_move(stage,archive)
from=java.nio.file.Paths.get(stage,javaArray('java.lang.String',0));
to=java.nio.file.Paths.get(archive,javaArray('java.lang.String',0));
opts=javaArray('java.nio.file.CopyOption',2);
opts(1)=java.nio.file.StandardCopyOption.valueOf('REPLACE_EXISTING');
opts(2)=java.nio.file.StandardCopyOption.valueOf('ATOMIC_MOVE');
for attempt=1:60
 try,java.nio.file.Files.move(from,to,opts);return;
 catch e
  if ~contains(e.message,'AccessDeniedException')||attempt==60,rethrow(e);end
  pause(.5);
 end
end
end

function mc_style_workbooks(cfg)
books={'Table_03_Monte_Carlo_Statistics.xlsx','Monte_Carlo_Trials_and_Samples.xlsx','Figure_10_Attitude_MAE_Box_Plots.xlsx','Figure_11_Updates_vs_Attitude_MAE.xlsx'};
files=dir(fullfile(cfg.output,'*.xlsx'));files=files(ismember({files.name},books));assert(numel(files)==4);
for k=1:numel(files)
 target=fullfile(files(k).folder,files(k).name);tmp=tempname;mkdir(tmp);
 guard=onCleanup(@()mc_util('cleanup',tmp));pkg=fullfile(tmp,'pkg');mkdir(pkg);unzip(target,pkg);
 style=fullfile(pkg,'xl','styles.xml');doc=xmlread(style);
 fonts=doc.getElementsByTagName('fonts').item(0);fills=doc.getElementsByTagName('fills').item(0);
 xfs=doc.getElementsByTagName('cellXfs').item(0);
 fontid=str2double(char(fonts.getAttribute('count')));fillid=str2double(char(fills.getAttribute('count')));
 xf0=str2double(char(xfs.getAttribute('count')));
 font=doc.createElement('font');mc_sub(font,'sz','val','11');mc_sub(font,'name','val','Calibri');fonts.appendChild(font);
 headerfont=font.cloneNode(true);mc_sub(headerfont,'b','','');mc_sub(headerfont,'color','rgb','FF17365D');fonts.appendChild(headerfont);fonts.setAttribute('count',num2str(fontid+2));
 fill=doc.createElement('fill');pattern=doc.createElement('patternFill');pattern.setAttribute('patternType','solid');mc_sub(pattern,'fgColor','rgb','FFE7EFF7');mc_sub(pattern,'bgColor','indexed','64');fill.appendChild(pattern);fills.appendChild(fill);fills.setAttribute('count',num2str(fillid+1));
 for typ=0:3
  xf=doc.createElement('xf');xf.setAttribute('fontId',num2str(fontid));xf.setAttribute('fillId','0');xf.setAttribute('borderId','0');xf.setAttribute('xfId','0');xf.setAttribute('applyFont','1');
  number=0;if typ==2,number=11;elseif typ==3,number=1;end;xf.setAttribute('numFmtId',num2str(number));xf.setAttribute('applyNumberFormat','1');
  align=doc.createElement('alignment');align.setAttribute('vertical','center');if typ==0,align.setAttribute('wrapText','1');end
  if typ==1,xf.setAttribute('fontId',num2str(fontid+1));xf.setAttribute('fillId',num2str(fillid));xf.setAttribute('applyFill','1');align.setAttribute('wrapText','1');end
  xf.appendChild(align);xf.setAttribute('applyAlignment','1');xfs.appendChild(xf);
 end
 xfs.setAttribute('count',num2str(xf0+4));xmlwrite(style,doc);
 shared={};sf=fullfile(pkg,'xl','sharedStrings.xml');if isfile(sf),sd=xmlread(sf);si=sd.getElementsByTagName('si');for t=0:si.getLength()-1,shared{t+1}=char(si.item(t).getTextContent());end,end
 sheets=dir(fullfile(pkg,'xl','worksheets','sheet*.xml'));
 for s=1:numel(sheets)
  fn=fullfile(sheets(s).folder,sheets(s).name);d=xmlread(fn);root=d.getDocumentElement();
  views=d.getElementsByTagName('sheetViews');if views.getLength()>0,root.removeChild(views.item(0));end
  views=d.createElement('sheetViews');v=d.createElement('sheetView');v.setAttribute('workbookViewId','0');v.setAttribute('showGridLines','0');
  pane=d.createElement('pane');pane.setAttribute('ySplit','1');pane.setAttribute('topLeftCell','A2');pane.setAttribute('activePane','bottomLeft');pane.setAttribute('state','frozen');v.appendChild(pane);views.appendChild(v);
  data=d.getElementsByTagName('sheetData').item(0);colsOld=d.getElementsByTagName('cols');if colsOld.getLength()>0,root.removeChild(colsOld.item(0));end
  formatNode=d.getElementsByTagName('sheetFormatPr');if formatNode.getLength()>0,root.insertBefore(views,formatNode.item(0));else,root.insertBefore(views,data);end
  hc=data.getElementsByTagName('row').item(0).getElementsByTagName('c');headerCells=hc.getLength();widths=repmat(25,1,max(1,headerCells));
  cols=d.createElement('cols');
  for c=1:max(1,headerCells)
   if headerCells>0,key=mc_cell_text(hc.item(c-1),shared);else,key='';end
   if contains(key,{'Message','Definition','Detail'}),widths(c)=85;elseif contains(key,{'Meaning','Reference','Parameter','Column','Path'}),widths(c)=55;elseif contains(key,'Hash'),widths(c)=45;end
   if headerCells==1,widths(c)=110;end
   col=d.createElement('col');col.setAttribute('min',num2str(c));col.setAttribute('max',num2str(c));col.setAttribute('width',num2str(widths(c)));col.setAttribute('customWidth','1');cols.appendChild(col);
  end
  root.insertBefore(cols,data);
  rows=d.getElementsByTagName('row');
  for r=0:rows.getLength()-1
   row=rows.item(r);first=strcmp(char(row.getAttribute('r')),'1');rh=22;row.setAttribute('customHeight','1');if first,rh=46;end
   cells=row.getElementsByTagName('c');for c=0:cells.getLength()-1
    cell=cells.item(c);sty=xf0;
    if first,sty=xf0+1;
    elseif ~ismember(char(cell.getAttribute('t')),{'s','inlineStr','str','b','e'})
     value=cell.getElementsByTagName('v');if value.getLength()>0
      x=str2double(char(value.item(0).getTextContent()));if isfinite(x),if x==fix(x)&&abs(x)<1e10,sty=xf0+3;else,sty=xf0+2;end,end
     end
    end
    cell.setAttribute('s',num2str(sty));
    if sty==xf0
     text=mc_cell_text(cell,shared);address=char(cell.getAttribute('r'));letters=regexp(address,'^[A-Z]+','match','once');ci=0;for letter=letters,ci=26*ci+double(letter)-64;end
     if ci>0&&ci<=numel(widths),lines=strsplit(text,newline);nlines=0;for line=lines,weighted=sum(1+(double(line{1})>255));nlines=nlines+max(1,ceil(weighted/max(1,widths(ci)-2)));end;rh=max(rh,min(409.5,nlines*16));end
    end
   end
   row.setAttribute('ht',num2str(rh));
  end
  xmlwrite(fn,d);
 end
 clean_properties(pkg);
 all=dir(fullfile(pkg,'**','*'));all=all(~[all.isdir]);relative=cellfun(@(p,n)erase(fullfile(p,n),[pkg filesep]),{all.folder},{all.name},'UniformOutput',false);
 packed=fullfile(tmp,'styled.zip');zip(packed,relative,pkg);mc_atomic_commit(packed,target,cfg.root);
 fprintf('STYLED %s (values untouched)\n',files(k).name);
 clear guard;
end

end
function text=mc_cell_text(cell,shared)
type=char(cell.getAttribute('t'));value=cell.getElementsByTagName('v');text='';
if strcmp(type,'s')&&value.getLength()>0,j=str2double(char(value.item(0).getTextContent()))+1;if j>=1&&j<=numel(shared),text=shared{j};end
elseif ismember(type,{'inlineStr','str'}),t=cell.getElementsByTagName('t');for j=0:t.getLength()-1,text=[text char(t.item(j).getTextContent())];end
end
end
    function child=mc_sub(parent,tag,key,value)
     child=parent.getOwnerDocument().createElement(tag);if ~isempty(key),child.setAttribute(key,value);end;parent.appendChild(child);
    end

function clean_properties(pkg)
f=fullfile(pkg,'docProps','core.xml');
if ~isfile(f),return,end
d=xmlread(f);
for name={'dc:creator','cp:lastModifiedBy'}
    elements=d.getElementsByTagName(name{1});
    for j=0:elements.getLength()-1,elements.item(j).setTextContent('');end
end
xmlwrite(f,d);
end

function mc_export_tables(cfg,state,phase)
if nargin<3,phase='final';end
archive=fullfile(cfg.output,'Monte_Carlo_Trials_and_Samples.xlsx');tmpRoot=tempname;mkdir(tmpRoot);guard=onCleanup(@()mc_util('cleanup',tmpRoot));temp=fullfile(tmpRoot,'checkpoint.xlsx');
writetable(state.Scenarios,temp,'Sheet','ScenarioParameters');
writetable(state.Trials(state.Trials.Kind=="random",:),temp,'Sheet','TrialMetrics');
writetable(state.Trials(state.Trials.Kind=="center",:),temp,'Sheet','CenterBaseline');
writetable(state.Satellites,temp,'Sheet','SatelliteMetrics');writetable(state.Attempts,temp,'Sheet','AttemptHistory');
public=public_settings(cfg);public.root='.';public.output='results/4.4';
if isfield(state,'RunConfig')
 config=state.RunConfig;
else
config=mc_util('config_table',public);meta=table(["_meta.ExperimentID";"_meta.CleanupStatus";"_meta.MATLABVersion"],[NaN;NaN;NaN], ...
 [state.ExperimentID;state.CleanupStatus;string(version)],zeros(3,1),zeros(3,1),zeros(3,1), ...
 'VariableNames',config.Properties.VariableNames);config.Parameter=string(config.Parameter);config.TextValue=string(config.TextValue);config=[config;meta];
end
writetable(config,temp,'Sheet','RunConfig');writetable(state.Schema,temp,'Sheet','Schema');writetable(mc_schema('dictionary'),temp,'Sheet','Dictionary');writetable(state.SourceAudit,temp,'Sheet','SourceHashes');writetable(state.Factors,temp,'Sheet','RandomFactors');
if ~isempty(state.Checks),writetable(state.Checks,temp,'Sheet','Checks');end
assert(any(sheetnames(temp)=="TrialMetrics"));
mc_atomic_commit(temp,archive,cfg.root);
if strcmp(phase,'checkpoint'),return,end
summary=state.Summary;
f=fullfile(cfg.output,'Table_03_Monte_Carlo_Statistics.xlsx');
fields=fieldnames(summary);for k=1:numel(fields),if istable(summary.(fields{k})),writetable(summary.(fields{k}),f,'Sheet',fields{k},'WriteMode','overwritesheet');end,end
writetable(mc_schema('dictionary'),f,'Sheet','MetricDefinitions','WriteMode','overwritesheet');writetable(config,f,'Sheet','RunConfig','WriteMode','overwritesheet');
R=state.Trials(state.Trials.Kind=="random" & state.Trials.NumericalValid,:);
ttc=startsWith(R.MethodID,"TTC_");
note=sprintf('%d valid TTC runs, %d fixed reference rejections, %d successful condition-specific design checks.',sum(ttc),sum(ttc & R.OriginalParameterCheckPassed==0),sum(ttc & R.ProofCheckPassed==1));
writecell({'Notes';['ExperimentID=' char(state.ExperimentID)];'CENTER is excluded from randomized operating conditions.';
 'The completion count is independent of performance and convergence thresholds.';
 'Type 7 quantiles and sample standard deviations use valid trials. BoxStats stores 1.5 IQR diagnostics.';
 'Percentile bootstrap confidence limits use an independent random stream.';
 'SatRatio averages the time fractions for 12 channels. Control effort integrates squared saturated torque.';note},f,'Sheet','Notes','WriteMode','overwritesheet');
end

function mc_draw_plots(cfg,state)
T=state.Trials(state.Trials.Kind=="random",:);ids=cfg.method_ids;
long=T(:,{'ExperimentID','ScenarioID','MethodID','AttitudeMAE30','TotalUpdates','NumericalValid','Status','ScenarioHash'});
long.Valid=long.NumericalValid&isfinite(long.AttitudeMAE30)&isfinite(long.TotalUpdates);
seed=NaN(height(long),1);for k=1:height(long),j=find(state.Scenarios.ScenarioID==long.ScenarioID(k));assert(numel(j)==1);seed(k)=state.Scenarios.ScenarioSeed(j);end;long.ScenarioSeed=seed;
boxRows={};outlier=false(height(long),1); xpos=NaN(height(long),1);
for m=1:5
 ix=find(long.MethodID==string(ids{m})&long.Valid);x=long.AttitudeMAE30(ix);
 if isempty(x),q=[NaN NaN NaN];low=NaN;high=NaN;iqr=NaN;else,q=mc_util('quantile',x,[.25 .5 .75]);iqr=q(3)-q(1);inside=x>=q(1)-1.5*iqr&x<=q(3)+1.5*iqr;low=min(x(inside));high=max(x(inside));outlier(ix)=~inside;end
 if numel(ix)==1,xpos(ix)=m;else,xpos(ix)=m+linspace(-.085,.085,numel(ix)).';end
 boxRows(end+1,:)={ids{m},sum(long.MethodID==string(ids{m})),numel(x),sum(long.MethodID==string(ids{m})&~long.Valid),q(1),q(2),q(3),iqr,low,high};
end
long.BoxX=xpos;long.IsOutlier=outlier;
boxStats=cell2table(boxRows,'VariableNames',{'MethodID','N_requested','N_valid','N_failed_or_pending','Q1','Median','Q3','IQR','WhiskerLow','WhiskerHigh'});
file=fullfile(cfg.output,'Figure_10_Attitude_MAE_Box_Plots.xlsx');writetable(wide(long,ids,{'AttitudeMAE30'}),file,'Sheet','Samples','WriteMode','overwritesheet');writetable(long,file,'Sheet','LongData','WriteMode','overwritesheet');writetable(boxStats,file,'Sheet','BoxStats','WriteMode','overwritesheet');
writetable(state.Trials(state.Trials.Kind=="center",{'ScenarioID','MethodID','AttitudeMAE30','NumericalValid'}),file,'Sheet','CenterBaseline','WriteMode','overwritesheet');
writetable(plot_dictionary(),file,'Sheet','Dictionary','WriteMode','overwritesheet');
writecell({'Notes';['ExperimentID=' char(state.ExperimentID)]; ...
 'The plot uses Samples. The center is reported separately. One trial averages 12 component integrals over the final 30 s.';
 'The paper uses the extremes as whiskers and the medians of each ordered half as quartiles.';
 'BoxStats, BoxX and IsOutlier are diagnostic fields. Type 7 quartiles and the 1.5 IQR rule do not filter samples.'},file,'Sheet','Notes');
pairs={};
 for id=cfg.plot.paired_ids
  a=find(long.ScenarioID==string(id{1})&long.MethodID=="Proposed"&long.Valid);
  for m=2:5
   b=find(long.ScenarioID==string(id{1})&long.MethodID==string(ids{m})&long.Valid);
   if numel(a)==1&&numel(b)==1,pairs(end+1,:)={id{1},ids{m},long.TotalUpdates(a),long.AttitudeMAE30(a),long.TotalUpdates(b),long.AttitudeMAE30(b)};end
  end
 end
file=fullfile(cfg.output,'Figure_11_Updates_vs_Attitude_MAE.xlsx');writetable(long,file,'Sheet','ScatterPoints','WriteMode','overwritesheet');writetable(wide(long,ids,{'TotalUpdates','AttitudeMAE30'}),file,'Sheet','PairedWide','WriteMode','overwritesheet');
summary=state.Summary;writetable(summary.MainSummary(:,{'MethodID','N_requested','N_valid','AttitudeMAE30_Mean','AttitudeMAE30_Median','TotalUpdates_Mean','TotalUpdates_Median'}),file,'Sheet','Stats','WriteMode','overwritesheet');
if isempty(pairs),pairs=cell(0,6);end
writetable(cell2table(pairs,'VariableNames',{'ScenarioID','Comparator','ProposedUpdates','ProposedMAE','ComparatorUpdates','ComparatorMAE'}),file,'Sheet','PairLines','WriteMode','overwritesheet');
writetable(plot_dictionary(),file,'Sheet','Dictionary','WriteMode','overwritesheet');
writecell({'Notes';['ExperimentID=' char(state.ExperimentID)]; ...
 'Each point represents one randomized condition and method. CENTER is excluded.';
 'Updates are counted for all followers on (0,360] without jitter. The vertical scale is logarithmic.';
 'PairLines retains the selected pair records. No connecting segments are drawn.'},file,'Sheet','Notes');
end
function W=wide(T,ids,metrics)
names=unique(T.ScenarioID,'stable');W=table(names,'VariableNames',{'ScenarioID'});
for m=1:5
 prefix=matlab.lang.makeValidName(ids{m});for key=metrics,W.([prefix '_' key{1}])=NaN(height(W),1);end;W.([prefix '_Status'])=strings(height(W),1);
 for i=1:height(W),ix=find(T.ScenarioID==W.ScenarioID(i)&T.MethodID==string(ids{m}));if isempty(ix),continue,end;assert(numel(ix)==1);for key=metrics,W.([prefix '_' key{1}])(i)=T.(key{1})(ix);end;W.([prefix '_Status'])(i)=T.Status(ix);end
end
end

function checks=mc_validate_results(cfg,state,phase)
if nargin<3,phase='core';end
expected=manifest('4.4');
files=dir(cfg.output);files=files(~ismember({files.name},{'.','..'}));
assert(~any([files.isdir]) && isequal(sort({files.name}),sort(expected)),'MC:Files','Expected four workbooks and two plots.');
if strcmp(phase,'final')
 final_read(cfg,state);
 checks=state.Checks;return
end
T=state.Trials;random=T(T.Kind=="random",:);valid=random.NumericalValid;
names={};passed=[];detail={};
check('Unique condition and method keys',height(unique(T(:,{'ExperimentID','ScenarioID','MethodID'})))==height(T),sprintf('%d unique records',height(T)));
for i=1:height(state.Scenarios)
 id=string(state.Scenarios.ScenarioID(i));rows=T(T.ScenarioID==id,:);check(['All methods present for ' char(id)],height(rows)==5,'All five methods have a status, including unsuccessful runs.');
 ok=rows.NumericalValid;
 check(['Applied physical hash for ' char(id)],all(rows.AppliedPhysicalHash(ok)==rows.ScenarioHash(ok)),char(state.Scenarios.ScenarioHash(i)));
 c=rows(ismember(rows.MethodID,["TTC_2p8Hz","TTC_0p5Hz"])&rows.NumericalValid,:);
 if height(c)==2,check(['TTC clock isolation for ' char(id)],c.CaseConfigurationHash(1)==c.CaseConfigurationHash(2),'Compared P after excluding frequency and period.');end
end
for k=["center" "random"]
 ix=T.Kind==k;v=ix&T.NumericalValid;
 check(['Solver end time for ' char(k)],all(abs(T.SolverEndTime(v)-cfg.T)<1e-9),sprintf('Reached %.0f s in %d/%d runs',cfg.T,sum(v),sum(ix)));
end
check('Follower records',height(state.Satellites)==4*sum(T.NumericalValid),sprintf('%d records',height(state.Satellites)));
check('Numerical integration settings',all(T.MaxStepActual(T.InterfaceValid)==cfg.max_step)&all(T.RelTolActual(T.InterfaceValid)==cfg.rel_tol)&all(T.AbsTolActual(T.InterfaceValid)==cfg.abs_tol),'Verified model workspace and solver settings before each run.');
for k=1:height(T)
 if ~T.NumericalValid(k),continue,end
 s=state.Satellites(state.Satellites.ScenarioID==T.ScenarioID(k)&state.Satellites.MethodID==T.MethodID(k),:);
 x=[mean(s.AttitudeMAE30) mean(s.OmegaMAE30) mean(s.SatRatio) mean(s.SatAnyAxisRatio) sum(s.ControlEffort) sum(s.CommandEffort) sum(s.TailControlEffort) max(s.MaxCommandTorque)];
 y=T{k,{'AttitudeMAE30','OmegaMAE30','SatRatio','SatAnyAxisRatio','ControlEffort','CommandEffort','TailControlEffort','MaxCommandTorque'}};
 ok=isequal(sort(s.Follower),["F1";"F2";"F3";"F4"]) && sum(s.Updates)==T.TotalUpdates(k) && sum(s.TailUpdates)==T.Final30Updates(k);
 check(sprintf('Follower metrics %s %s',T.ScenarioID(k),T.MethodID(k)),ok && all(abs(x-y)<1e-11.*max(1,abs(y))),'Checked both MAEs, full and tail updates, both saturation measures, torque integrals and peaks.');
 a=jsondecode(char(extractAfter(T.OriginalParameterMessage(k),"MC44_AUDIT=")));
 ok=a.SaturationError<=1e-10 && a.InputError<1e-10 && a.LeaderError<1e-8 && T.InertiaMinEigenvalue(k)>0;
 if isfield(a,'EventCount'),ok=ok && isequal(a.EventCount(:),s.Updates);end
 if startsWith(T.MethodID(k),"TTC")
  fast=T.FrequencyHz(k)==2.8;
  ok=ok && abs(a.Period-1/T.FrequencyHz(k))<1e-14 && T.TotalUpdates(k)==716+3312*fast && T.Final30Updates(k)==56+276*fast;
 end
 check(sprintf('Environment and logs %s %s',T.ScenarioID(k),T.MethodID(k)),ok,sprintf('Reference %.3g, disturbance and fault %.3g, saturation %.3g, minimum actual inertia eigenvalue %.6g',a.LeaderError,a.InputError,a.SaturationError,T.InertiaMinEigenvalue(k)));
end
fbox=fullfile(cfg.output,'Figure_10_Attitude_MAE_Box_Plots.xlsx');fscatter=fullfile(cfg.output,'Figure_11_Updates_vs_Attitude_MAE.xlsx');
B=readtable(fbox,'Sheet','LongData','TextType','string');P=readtable(fscatter,'Sheet','ScatterPoints','TextType','string');
for k=1:height(random)
 b=find(string(B.ScenarioID)==random.ScenarioID(k)&string(B.MethodID)==random.MethodID(k));p=find(string(P.ScenarioID)==random.ScenarioID(k)&string(P.MethodID)==random.MethodID(k));assert(numel(b)==1&&numel(p)==1);
 if random.NumericalValid(k),check(sprintf('Figure pair %s %s',random.ScenarioID(k),random.MethodID(k)),abs(B.AttitudeMAE30(b)-random.AttitudeMAE30(k))<1e-12&&abs(P.AttitudeMAE30(p)-random.AttitudeMAE30(k))<1e-12&&P.TotalUpdates(p)==random.TotalUpdates(k),'Both plot records match trial metrics.');end
end
summary=mc_summarize_results(cfg,state);main=readtable(fullfile(cfg.output,'Table_03_Monte_Carlo_Statistics.xlsx'),'Sheet','MainSummary','TextType','string');
check('Means, standard deviations and quantiles',same_numeric(main,summary.MainSummary),sprintf('%d valid random runs, center separate',sum(valid)));
pair=readtable(fullfile(cfg.output,'Table_03_Monte_Carlo_Statistics.xlsx'),'Sheet','PairedComparison','TextType','string');
check('Paired comparisons',same_numeric(pair,summary.PairedComparison),'Paired by valid trial ID, Proposed minus comparator.');
box=readtable(fbox,'Sheet','BoxStats','TextType','string');
links=readtable(fscatter,'Sheet','PairLines','TextType','string');
for j=1:5
 u=random(valid & random.MethodID==string(cfg.method_ids{j}),:);if isempty(u),continue,end
 q=mc_util('quantile',u.AttitudeMAE30,[.25 .50 .75]);
 check(['Box diagnostics ' cfg.method_ids{j}],max(abs(q(:)-[box.Q1(j);box.Median(j);box.Q3(j)]))<1e-12 && box.N_valid(j)==height(u),'Type 7 quartiles of valid trials.');
 if j==1,pro=u;continue,end
 [~,ip,iu]=intersect(pro.ScenarioID,u.ScenarioID);
 e=pro.AttitudeMAE30(ip)-u.AttitudeMAE30(iu);c=pro.TotalUpdates(ip)-u.TotalUpdates(iu);
 if isempty(e),continue,end
 v=[mean(e) median(e) mean(c) median(c) mean(e<0) mean(c<0) mean(e<0 & c<0)];
 w=pair{j-1,{'MAEDifferenceMean','MAEDifferenceMedian','UpdatesDifferenceMean','UpdatesDifferenceMedian','ProposedLowerMAERate','ProposedFewerUpdatesRate','BothLowerRate'}};
 check(['Valid paired samples for ' cfg.method_ids{j}],pair.N_common_valid(j-1)==numel(e)&&max(abs(v-w))<1e-10,sprintf('%d  pairs, strict inequality',numel(e)));
end
for j=1:height(links)
 r=random(valid & random.ScenarioID==links.ScenarioID(j),:);a=r(r.MethodID=="Proposed",:);b=r(r.MethodID==links.Comparator(j),:);
 check(sprintf('Paired endpoints %s %s',links.ScenarioID(j),links.Comparator(j)),ismember(links.ScenarioID(j),string(cfg.plot.paired_ids)) && height(a)==1 && height(b)==1 && ...
  a.TotalUpdates==links.ProposedUpdates(j) && b.TotalUpdates==links.ComparatorUpdates(j) && abs(a.AttitudeMAE30-links.ProposedMAE(j))<1e-12 && abs(b.AttitudeMAE30-links.ComparatorMAE(j))<1e-12,'Original counts and attitude MAE for each method.');
end
for base={'Figure_10_Attitude_MAE_Box_Plots','Figure_11_Updates_vs_Attitude_MAE'}
 p=fullfile(cfg.output,[base{1} '.png']);info=imfinfo(p);dpi=NaN;
 if isfield(info,'XResolution'),dpi=info.XResolution;if isfield(info,'ResolutionUnit')&&strcmpi(info.ResolutionUnit,'meter'),dpi=dpi*.0254;end,end
 check(['PNG and spreadsheet pair ' base{1}],isfile(fullfile(cfg.output,[base{1} '.xlsx']))&&abs(dpi-cfg.plot.dpi)<1 && ~isempty(imread(p)),sprintf('%.3f dpi, %d × %d px',dpi,info.Width,info.Height));
end
post=mc_util('audit',cfg);
check('Program manifest',height(post)==18,'Four method folders with four files each, plus two experiment files.');
check('Output manifest',numel(files)==6,'Four spreadsheets and two PNG files.');
check('Source integrity',isequal(post.CurrentFileSHA256,cfg.source.CurrentFileSHA256),'Eighteen program hashes compared with the start of this execution.');
archive=fullfile(cfg.output,'Monte_Carlo_Trials_and_Samples.xlsx');
[channel,extra]=channel_records(archive,cfg);
checks=[state.Checks(state.Checks.Check=="ReferenceSamples",:);table(string(names(:)),logical(passed(:)),string(detail(:)),'VariableNames',{'Check','Passed','Detail'});extra];
if any(~checks.Passed),disp(checks(~checks.Passed,:));error('MC:FinalValidation','Some consistency checks failed.');end
scratch=tempname;mkdir(scratch);guard=onCleanup(@()mc_util('cleanup',scratch));tmp=fullfile(scratch,'checked.xlsx');copyfile(archive,tmp);writetable(checks,tmp,'Sheet','Checks','WriteMode','overwritesheet');
mc_atomic_commit(tmp,archive,cfg.root);
fprintf('FINAL VALIDATION PASSED %d checks; random_valid=%d/%d\n',height(checks),sum(valid),height(random));
    function check(name,ok,msg),names{end+1}=name;passed(end+1)=logical(ok);detail{end+1}=msg;end
end
function ok=same_numeric(a,b)
ok=height(a)==height(b);if ~ok,return,end
if ismember('MethodID',b.Properties.VariableNames),ok=ok&&isequal(string(a.MethodID),string(b.MethodID));end
for f=b.Properties.VariableNames,n=f{1};if isnumeric(b.(n)),x=a.(n);if ~isnumeric(x),x=str2double(string(x));end;y=b.(n);ok=ok&&all((isnan(x)&isnan(y))|abs(x-y)<=1e-11*max(1,abs(y)));end,end
end
function [C,checks]=channel_records(file,cfg)
read=@(sheet)readtable(file,'Sheet',sheet,'TextType','string','VariableNamingRule','preserve');
P=read('ScenarioParameters');S=read('SatelliteMetrics');
out=struct([]);n=0;names=strings(0,1);ok=false(0,1);details=strings(0,1);
g0=cfg.center.proposed.Gamma0;d=sum(cfg.center.common.A,2)+diag(cfg.center.common.B);
L=.30*.12*d.*min(g0,[],1).';U=1.05*d.*max(g0,[],1).';tol=1e-10;
for sheet=["CenterBaseline","TrialMetrics"]
 T=read(sheet);T=T(T.MethodID=="Proposed" & ismember(lower(string(T.NumericalValid)),["true","1"]),:);
 for j=1:height(T)
  id=T.ScenarioID(j);p=P(P.ScenarioID==id,:);assert(height(p)==1 && p.ScenarioHash==T.ScenarioHash(j));
  a=jsondecode(char(extractAfter(T.OriginalParameterMessage(j),"MC44_AUDIT=")));
  assert(T.ChannelAssumptionPassed(j)==double(all(a.Passed)));
  for i=1:4
   r=S(S.ScenarioID==id & S.MethodID=="Proposed" & S.Follower=="F"+string(i),:);assert(height(r)==1);
   g=p{1,compose("Gamma_%d_"+string(i)+"_1",1:3)};
   D=.12*d(i)*min(g);req=max(.30*D,L(i));peak=r.MaxCommandTorque;h=1;
   if peak>0,h=min(1,p.u_max_1_1_1/peak);end
   safe=d(i)*min(g)*h-req;upper=U(i)-d(i)*max(g);
   n=n+1;
   v=struct('ID',id,'Kind',T.Kind(j),'Follower',string(i),'D',a.D(i),'Req',req,'Variable',.30*D>L(i), ...
    'Positive',logical(a.Positive(i)),'Alpha',a.alpha(i),'Snapshot',logical(a.Snapshot(i)),'Gain',a.g_snapshot(i), ...
    'Initial',logical(a.InitialOK(i)),'Direct',logical(a.Passed(i)),'Low',a.MarginLow(i),'High',a.MarginHigh(i), ...
    'LowTime',a.LowTime(i),'LowAxis',a.LowAxis(i),'HighTime',a.HighTime(i),'HighAxis',a.HighAxis(i), ...
    'Safe',safe,'Upper',upper,'Conservative',safe>=-tol && upper>=-tol,'Peak',peak, ...
    'Events',r.Updates,'Tail',r.TailUpdates,'Reset',a.ResetMax(i),'Ratio',a.MinLambdaOverD(i));
   if n==1,out=v;else,out(n)=v;end
   names(n,1)=sprintf('Channel cross-check %s F%d',id,i);
   ok(n,1)=abs(a.D(i)-D)<1e-14 && abs(a.L_req(i)-req)<1e-14 && a.EventCount(i)==r.Updates && ...
    abs(v.Ratio*v.D-req-v.Low)<tol && safe<=v.Low+tol && upper<=v.High+tol && r.MaxActualTorque<=p.u_max_1_1_1+tol && ...
    v.Direct==logical(a.SatOK(i)&&a.RatioOK(i)&&a.LambdaOK(i)&&a.InitialOK(i)) && all(a.Coefficients(i,2:6)>0)==v.Positive;
   details(n,1)=sprintf('Eq. (8) passed %d, lower %.12g (axis %d, %.10g s), upper %.12g (axis %d, %.10g s). Eq. (55) passed %d, lower %.12g, upper %.12g. Initial %d, positivity %d, snapshot %d, updates %d.', ...
    v.Direct,v.Low,v.LowAxis,v.LowTime,v.High,v.HighAxis,v.HighTime,v.Conservative,safe,upper,v.Initial,v.Positive,v.Snapshot,v.Events);
  end
 end
end
C=struct2table(out);checks=table(names,ok,details,'VariableNames',{'Check','Passed','Detail'});
end

function final_read(cfg,state)
order={["MainSummary","MetricDetails","PerSatellite","PairedComparison","FailureSummary","Dictionary","RandomRanges","MetricDefinitions","RunConfig","Notes"], ...
 ["ScenarioParameters","TrialMetrics","CenterBaseline","SatelliteMetrics","AttemptHistory","RunConfig","Schema","Dictionary","SourceHashes","RandomFactors","Checks"], ...
 ["Samples","LongData","BoxStats","CenterBaseline","Dictionary","Notes"],["ScatterPoints","PairedWide","Stats","PairLines","Dictionary","Notes"]};
books={'Table_03_Monte_Carlo_Statistics.xlsx','Monte_Carlo_Trials_and_Samples.xlsx', ...
 'Figure_10_Attitude_MAE_Box_Plots.xlsx','Figure_11_Updates_vs_Attitude_MAE.xlsx'};
for k=1:4
 file=fullfile(cfg.output,books{k});
 assert(isequal(sheetnames(file),order{k}(:)));
 for sheet=order{k}
  a=readcell(file,'Sheet',sheet);assert(~isempty(a));
  if k==2
   if ismember(sheet,["TrialMetrics","CenterBaseline","AttemptHistory"]),assert(size(a,2)==73);end
   if sheet=="SatelliteMetrics",assert(isequal(size(a),[height(state.Satellites)+1 22]));end
   if sheet=="Checks",assert(isequal(size(a),[height(state.Checks)+1 3]));end
   if sheet=="RunConfig",assert(size(a,2)==6);end
  end
   if sheet=="Notes"
      assert(any(contains(string(a),"ExperimentID="+state.ExperimentID),'all'));
   end
   txt=string(a);txt(ismissing(txt))="";
   assert(~any(contains(txt,regexpPattern(['[' char(19968) '-' char(40959) ']'])),'all'),'Expected English workbook text.');
 end
end
fprintf('Readback complete. Four workbooks and two plots for %s.\n',state.ExperimentID);
end

function state=load_mc(cfg)
% Compare to the archived source manifest when loading the paper sample.
% Fresh batches instead carry the current two drivers and sixteen sources.
archive=fullfile(cfg.output,'Monte_Carlo_Trials_and_Samples.xlsx');
f=fullfile(cfg.output,'Table_03_Monte_Carlo_Statistics.xlsx');
box=fullfile(cfg.output,'Figure_10_Attitude_MAE_Box_Plots.xlsx');
points=fullfile(cfg.output,'Figure_11_Updates_vs_Attitude_MAE.xlsx');
N=cfg.N_runs;if strcmp(cfg.mode,'pilot'),N=cfg.N_pilot;end
[S,T,schema,F]=mc_generate_scenarios(cfg,N);
check_samples(cfg,S,T,schema,F,archive);
config=mc_read(archive,'RunConfig');k=string(config.Parameter)=="_meta.ExperimentID";
assert(sum(k)==1);id=string(config.TextValue(k));
source=mc_read(archive,'SourceHashes');
if startsWith(id,"MC44_formal_")
    assert(id=="MC44_formal_8125332bc9d4bb19" && height(source)==16);
    assert(all(source.ZipFileSHA256==source.CurrentFileSHA256));
    original=source.ZipFileSHA256+"|"+source.ArchiveSHA256;
    assert(strcmp(digest(unicode2native(char(strjoin(original,newline)),'UTF-8')),'3323b3d3dbea24a6399487808d9e3f3099b4a1995b8f855aadd20298d4f7d2de'), ...
        'Archived source manifest does not match the verified paper sources.');
    provenance="Paper archive";
else
    current=audit_sources(cfg);
    assert(height(source)==18 && isequal(string(current.File),string(source.File)) && ...
        isequal(string(current.CurrentFileSHA256),string(source.CurrentFileSHA256)) && ...
        all(ismember(lower(string(source.Identical)),["1","true"])), ...
        'Study:Source','Source manifest mismatch.');
    provenance="Reproduced experiment";
end
for item={f,box,points}
    note=readcell(item{1},'Sheet','Notes');
    assert(any(contains(string(note),"ExperimentID="+id),'all'),'Check the experiment ID in Notes.');
end
trials=[read_archive(archive,'CenterBaseline',mc_schema('trial')); ...
    read_archive(archive,'TrialMetrics',mc_schema('trial'))];
sat=read_archive(archive,'SatelliteMetrics',mc_schema('satellite'));
attempts=read_archive(archive,'AttemptHistory',mc_schema('trial'));
checks=mc_read(archive,'Checks');
checks.Passed=ismember(lower(string(checks.Passed)),["1","true"]);
assert(all(checks.Passed) && height(trials)==5*height(T) && all(trials.ExperimentID==id) && ...
       all(sat.ExperimentID==id) && height(sat)==4*sum(trials.NumericalValid));
key=trials.ScenarioID+"|"+trials.MethodID;
wanted=repelem(T.ScenarioID,5)+"|"+repmat(string(cfg.method_ids(:)),height(T),1);
[ok,idx]=ismember(wanted,key);assert(all(ok)&&numel(unique(key))==numel(wanted));
trials=trials(idx,:);
state=struct('ExperimentID',id,'Provenance',provenance,'RunConfig',config,'Scenarios',T, ...
    'Schema',schema,'Factors',F,'SourceAudit',source,'Trials',trials,'Satellites',sat, ...
    'Attempts',attempts,'Checks',checks,'CleanupStatus',string(config.TextValue(config.Parameter=="_meta.CleanupStatus")));
state.Sampling="Time integrals use solver logs. The archive retains metrics and plot coordinates only.";
state=mc_recheck_parameters(cfg,state,S);
for sheet=["MainSummary","MetricDetails","PerSatellite","PairedComparison","FailureSummary","Dictionary","RandomRanges"]
    state.Summary.(sheet)=mc_read(f,sheet);
end
for sheet=["Samples","LongData","BoxStats","CenterBaseline"]
    state.Figure10.(sheet)=mc_read(box,sheet);
end
for sheet=["ScatterPoints","PairedWide","Stats","PairLines"]
    state.Figure11.(sheet)=mc_read(points,sheet);
end
summary=mc_summarize_results(cfg,state);
assert(same_numeric(state.Summary.MainSummary,summary.MainSummary) && ...
    same_numeric(state.Summary.PairedComparison,summary.PairedComparison),'Summary does not reproduce from trial data.');
R=trials(trials.Kind=="random",:);
for tab={state.Figure10.LongData,state.Figure11.ScatterPoints}
    B=tab{1};assert(height(B)==height(R));
    [ok,idx]=ismember(R.ScenarioID+"|"+R.MethodID,B.ScenarioID+"|"+B.MethodID);
    assert(all(ok) && all(B.ExperimentID(idx)==id) && all(B.TotalUpdates(idx)==R.TotalUpdates) && ...
        all(B.ScenarioHash(idx)==R.ScenarioHash) && all(abs(B.AttitudeMAE30(idx)-R.AttitudeMAE30)<1e-12), ...
        'Plot samples disagree with trial metrics.');
end
end

function T=mc_read(filename,sheet)
T=readtable(filename,'Sheet',sheet,'TextType','string','VariableNamingRule','preserve');
if strcmp(sheet,'MetricDetails') && ismember('Metric',T.Properties.VariableNames)
    T.Metric(T.Metric=="MinChi")="MinZeta";
end
end

function mc_markdown(cfg,state)
M=state.Summary.MainSummary;P=state.Summary.PairedComparison;
f=fullfile(cfg.markdown,'Monte_Carlo_Experiment.md');
fid=fopen(f,'w','n','UTF-8');assert(fid>0);guard=onCleanup(@()fclose(fid));
fprintf(fid,'# Paired Monte Carlo experiment\n\n');
fprintf(fid,'Experiment ID %s. %s. The center baseline is excluded from all randomized summaries.\n\n', ...
    state.ExperimentID,state.Provenance);
fprintf(fid,'## Conditions and measurements\n\n');
fprintf(fid,['Run Experiment_Main(''montecarlo'') to start a new batch. See Monte_Carlo_Trials_and_Samples.xlsx for the configuration, sources and all paired records. ' ...
    'Trial j uses the mt19937ar stream with seed mod(%d + 104729 j, 2^32 - 1). Eleven independent uniform factors operate on groups of physical parameters. ' ...
    'All five methods share each draw. The topology and initial states remain fixed.\n\n'],cfg.seed);
fprintf(fid,'| Parameter | Variation | Unit |\n|---|---|---|\n');
ranges=state.Summary.RandomRanges;
for k=1:height(ranges)
    fprintf(fid,'| %s | %s, a = %.6g | %s |\n',ranges.ParameterField(k),ranges.RangeMeaning(k),ranges.Amplitude(k),string(ranges.AmplitudeUnit(k)));
end
fprintf(fid,['\nThe variable-step ode45 solver runs for %.0f s with a maximum step of %.4g s, relative tolerance %.1g and absolute tolerance %.1g. ' ...
    'The final %.0f s MAEs use trapezoidal integration of 12 absolute component errors. The held timestamp excludes initialization. ' ...
    'Channel saturation averages 12 time fractions. Squared torque uses the saturated output.\n\n'],cfg.T,cfg.max_step,cfg.rel_tol,cfg.abs_tol,cfg.tail_seconds);
fprintf(fid,'## Randomized operating conditions\n\n');
fprintf(fid,'| Control method | Valid | Attitude MAE, mean (SD) | Angular velocity MAE, rad/s, mean (SD) | Updates, mean (SD) | Channel saturation (%%) | Squared torque integral (N²·m²·s) |\n|---|---:|---:|---:|---:|---:|---:|\n');
for k=1:height(M)
    fprintf(fid,'| %s | %g | %.9g (%.9g) | %.9g (%.9g) | %.6g (%.6g) | %.6g | %.6g |\n', ...
        cfg.display_names{k},M.N_valid(k),M.AttitudeMAE30_Mean(k),M.AttitudeMAE30_Std(k),M.OmegaMAE30_Mean(k), ...
        M.OmegaMAE30_Std(k),M.TotalUpdates_Mean(k),M.TotalUpdates_Std(k),100*M.SatRatio_Mean(k),M.ControlEffort_Mean(k));
end
fprintf(fid,'\nQuantiles in the statistics workbook use Type 7 interpolation. Mean confidence intervals use %d bootstrap resamples with base seed %d. SD is the sample standard deviation.\n\n',cfg.bootstrap_B,cfg.bootstrap_seed);
fprintf(fid,'## Paired comparison\n\n| Comparator | Valid pairs | Proposed lower MAE | Fewer updates | Both |\n|---|---:|---:|---:|---:|\n');
for k=1:height(P)
    n=P.N_common_valid(k);
    fprintf(fid,'| %s | %d | %.0f | %.0f | %.0f |\n',P.Comparator(k),n,n*P.ProposedLowerMAERate(k),n*P.ProposedFewerUpdatesRate(k),n*P.BothLowerRate(k));
end
fprintf(fid,'\n## Verification and interpretation\n\n');
tr=state.Trials;tt=tr.Kind=="random" & startsWith(tr.MethodID,"TTC_");
fprintf(fid,['Of %d randomized TTC records, %d depart from the original fixed reference. The condition-specific design checks pass for %d records and %d runs are numerically valid. ' ...
    'Fixed reference rejections are retained separately from numerical failures.\n\n'],sum(tt),sum(tt&tr.OriginalParameterCheckPassed==0),sum(tt&tr.ProofCheckPassed==1),sum(tt&tr.NumericalValid));
[C,checks]=channel_records(fullfile(cfg.output,'Monte_Carlo_Trials_and_Samples.xlsx'),cfg);
fprintf(fid,['For Proposed, D is derived from the applied effectiveness before integration. The offline weights remain fixed. ' ...
    'Of %d follower records, %d pass the direct channel check and %d satisfy the conservative bound. Minimum direct lower and upper margins are %.10g and %.10g. ' ...
    'The independent channel checks passed for %d records. See Checks for the per-axis locations and snapshot diagnostics.\n\n'], ...
    height(C),sum(C.Direct),sum(C.Conservative),min(C.Low),min(C.High),sum(checks.Passed));
fprintf(fid,['Figure 10 uses the sample extremes as whiskers. The 1.5 IQR diagnostics in BoxStats do not remove outliers. ' ...
    'Figure 11 uses unshifted counts and a logarithmic vertical scale. The two TTC clocks have separate IDs. PairLines stores the original pair records only. ' ...
    'These trials describe sampled conditions and do not establish a general stability guarantee.\n']);
end

function paper_plots(cfg)
% Rebuild the two paper figures from saved coordinates with explicit IDs.
colors=[0 .447 .698;.835 .369 0;.35 .35 .35;0 .62 .451;.8 .475 .655];
markers={'o','s','^','d','v'};
files={'Figure_10_Attitude_MAE_Box_Plots','Figure_11_Updates_vs_Attitude_MAE'};
W=mc_read(fullfile(cfg.output,[files{1} '.xlsx']),'Samples');
S=mc_read(fullfile(cfg.output,[files{2} '.xlsx']),'ScatterPoints');
assert(~any(W.ScenarioID=="CENTER") && numel(unique(W.ScenarioID))==height(W));
assert(height(S)==5*height(W));
for panel=1:2
    fig=figure('Visible','off','Color','white','Units','centimeters','Position',[2 2 cfg.plot.width_cm 10.6]);
    guard=onCleanup(@()close(fig));
    ax=axes(fig,'Position',[.135 .165 .835 .79]);hold(ax,'on');box(ax,'on');
    set(ax,'YScale','log','FontName','Times New Roman','FontSize',11,'LineWidth',.8, ...
        'YGrid','on','GridAlpha',.13,'YMinorGrid','off','TickDir','out');
    h=gobjects(5,1);
    for j=1:5
        id=cfg.method_ids{j};color=colors(j,:);
        B=S(S.MethodID==string(id),:);
        [ok,k]=ismember(W.ScenarioID,B.ScenarioID);assert(all(ok)&&height(B)==height(W));
        y=W.([id '_AttitudeMAE30']);counts=B.TotalUpdates(k);
        assert(all(y>0) && all(abs(y-B.AttitudeMAE30(k))<1e-12));
        if startsWith(id,'TTC_'),assert(numel(unique(counts))==1);end
        if panel==1
            v=sort(y);n=numel(v);
            if n==30
                q=[v(8) mean(v(15:16)) v(23)];
            else
                q=[median(v(1:ceil(n/2))) median(v) median(v(floor(n/2)+1:end))];
            end
            fprintf('BOX %s N=%d min=%.10g Q1=%.10g median=%.10g Q3=%.10g max=%.10g\n',id,n,v(1),q,v(end));
            plot(ax,[j j NaN j j],[v(1) q(1) NaN q(3) v(end)],'-','Color',color,'LineWidth',1.2);
            plot(ax,j+[-.12 .12 NaN -.12 .12],[v(1) v(1) NaN v(end) v(end)],'-','Color',color,'LineWidth',1.2);
            patch(ax,j+[-.24 .24 .24 -.24],q([1 1 3 3]),.84+.16*color,'EdgeColor',color,'LineWidth',1.3);
            plot(ax,j+[-.24 .24],[q(2) q(2)],'-','Color',color,'LineWidth',2);
        else
            h(j)=scatter(ax,counts,y,32,color,markers{j},'LineWidth',1.05);
        end
    end
    ylabel(ax,'Attitude tracking MAE over the final 30 s');
    if panel==1
        set(ax,'XTick',1:5,'XTickLabel',cfg.display_names,'XLim',[.48 5.52],'TickLabelInterpreter','none');
        xlabel(ax,'Control method');
    else
        xlabel(ax,'Cumulative update count');
        xlim(ax,[0 ceil(max(S.TotalUpdates)/500)*500]);
        legend(ax,h,cfg.display_names,'Location','north','NumColumns',5,'Box','off','FontSize',9.5);
    end
    limits=[min(S.AttitudeMAE30)*.73 max(S.AttitudeMAE30)*1.35];
    if panel==2,limits(2)=limits(2)*2.2;end
    ylim(ax,limits);
    exportgraphics(fig,fullfile(cfg.output,[files{panel} '.png']),'Resolution',cfg.plot.dpi);
    clear guard
end
end

function out = base_engine(cfg,registry)
% Execute the five baseline configurations sequentially. Only explicit
% resume requests can load intermediate simulation results.
ids = {registry.id};
assert(isequal(ids,{'Proposed','DEFTC','AETC','TTC_2p8Hz','TTC_0p5Hz'}), ...
    'Unexpected method identifiers or presentation order.');
stage = cfg.mode;
out = struct('parameters',struct(),'proposed',struct(),'comparison',struct());
if ismember(stage,{'load','replot','export'})
    out = base_read(cfg,registry,[]);
    if ~strcmp(stage,'load')
        base_draw(cfg,registry,out);
    end
    return
end
if ~isfolder(cfg.work), mkdir(cfg.work); end
scratch = tempname; mkdir(scratch);
clean = onCleanup(@()base_clean_work(scratch));
commonNames = {'A','B','u_max','J','Delta_J','Gamma','U_b0','U_ba','nu_b','phi_b', ...
    'D_0_dist','D_a_dist','nu_d','phi_d','leader_offset','leader_amp','leader_freq', ...
    'leader_phase','Sigma_0','Omega_0','stop_time','max_step','rel_tol','abs_tol','mean_recorded_length'};
plans = struct;
resultsByID = struct;
[plans.Proposed,~] = base_execute(registry(strcmp(ids,'Proposed')),scratch,struct(),'init',[]);
common = struct;
for j=1:numel(commonNames)
    key = commonNames{j};
    common.(key) = plans.Proposed.P.(key);
end
keyfile = fullfile(cfg.work,'baseline_batch.mat');
experimentID = cfg.experimentID;
switch stage
    case 'interface'
        order = {'DEFTC','TTC_2p8Hz','AETC','TTC_0p5Hz','DEFTC'};
    case {'audit_deftc','rerun_aetc'}
        out = base_read(cfg,registry,[]);
        if strcmp(stage,'audit_deftc'), order = {'DEFTC'}; else, order = {'AETC'}; end
    case 'baseline'
        order = ids;
        token = char(java.util.UUID.randomUUID);
        save(keyfile,'experimentID','common','token');
    case 'resume'
        order = ids;
        assert(isfile(keyfile),'Experiment:Resume','No baseline checkpoint exists. Start a new baseline run.');
        batch = load(keyfile);
        assert(strcmp(experimentID,batch.experimentID) && isequaln(common,batch.common), ...
            'The experiment or baseline configuration changed. Start a new baseline run.');
        token = batch.token;
    otherwise
        error('Experiment:Mode','Unsupported baseline action %s.',stage);
end
for j=1:numel(order)
    id = order{j};
    checkpoint = fullfile(cfg.work,['baseline_' id '.mat']);
    if strcmp(stage,'resume') && isfile(checkpoint)
        saved = load(checkpoint);
        if strcmp(saved.experimentID,experimentID) && strcmp(saved.token,token) && ...
                strcmp(saved.R.id,id) && strcmp(saved.q.id,id) && ~saved.R.failed && saved.R.endTime==360
            resultsByID.(id) = saved.R;
            plans.(id) = saved.q;
            clear saved
            fprintf('Resumed %s from its validated baseline checkpoint.\n',id);
            continue
        end
        clear saved
    end
    method = registry(strcmp(ids,id));
    injected = common;
    if strcmp(id,'Proposed'), injected = struct; end
    [q,R] = base_execute(method,scratch,injected,stage,common);
    plans.(id) = q;
    if strcmp(stage,'interface'), continue, end
    if ismember(stage,{'audit_deftc','rerun_aetc'})
        T = out.comparison.Table_02_Baseline_Performance.Summary;
        row = find(strcmp(T(:,1),id));
        assert(isscalar(row));
        base_compare_metrics(T(row,:),R);
        fprintf('Independent baseline replay passed for %s.\n',id);
        return
    end
    resultsByID.(id) = R;
    partial = [checkpoint '.partial.mat'];
    save(partial,'R','q','experimentID','token','-v7.3');
    movefile(partial,checkpoint,'f');
    clear R q
end
for j=1:numel(ids)
    assert(isequaln(plans.(ids{j}).solver,plans.Proposed.solver),'Solver mismatch for %s.',ids{j});
end
a = plans.TTC_2p8Hz.P; b = plans.TTC_0p5Hz.P;
a.TTC = rmfield(a.TTC,{'f_c_Hz','T_c_s'});
b.TTC = rmfield(b.TTC,{'f_c_Hz','T_c_s'});
assert(isequaln(a,b),'TTC variants differ outside the sampling frequency and period.');
if strcmp(stage,'interface')
    fprintf('Alternating method interface checks passed.\n');
    return
end
for s = {'4.1','4.2','4.3'}
    folder = fullfile(cfg.results,s{1});
    if ~isfolder(folder), mkdir(folder); end
end
% The caller owns this same-volume staging tree and publishes it after validation.
base_export(cfg,registry,plans,resultsByID,token);
base_style_tables(cfg.results);
out = base_read(cfg,registry,resultsByID);
base_draw(cfg,registry,out);
fprintf('Baseline workbooks and figures verified.\n');
end

function [q,R] = base_execute(method,tmp,injected,stage,common)
% Leave the original model, the caller's path and unrelated SDI runs intact.
id = method.id;
main = method.main;
model = method.model;
vt = method.validator;
et = method.experiment;
hz = method.frequency;
R = [];
assert(~bdIsLoaded(model),'Save and close the loaded model %s first.',model);
d = tempname(tmp); mkdir(d);
mfiles = {main,vt,et};
for file = {[main '.m'],[vt '.m'],[et '.m'],[model '.slx']}
    copyfile(fullfile(method.source,file{1}),d);
end
prev = pwd; p = path; gen = Simulink.fileGenControl('getConfig');
runs = Simulink.sdi.getAllRunIDs;
guard = onCleanup(@()base_release(prev,p,gen,model,runs,mfiles));
cd(d); addpath(d,'-begin'); clear(mfiles{:}); rehash;
for j=1:3
    allpaths=which(mfiles{j},'-all');
    assert(~isempty(allpaths) && strcmpi(allpaths{1},fullfile(d,[mfiles{j} '.m'])) && ...
        strcmpi(which(mfiles{j}),allpaths{1}),'Incorrect method path for %s.',mfiles{j});
end
Simulink.fileGenControl('set','CacheFolder',fullfile(d,'cache'),'CodeGenFolder',fullfile(d,'codegen'),'createDir',true);
feval(main,1,@(P)base_inject(P,injected,hz));
assert(strcmpi(get_param(model,'FileName'),fullfile(d,[model '.slx'])));

P=getVariable(get_param(model,'ModelWorkspace'),'P');
if ~isempty(common)
    for name=fieldnames(common).',assert(isequaln(P.(name{1}),common.(name{1})),'Inconsistent shared parameter %s',name{1});end
end
actual=[5.20 4.72 5.06;4.82 4.98 5.16;5.08 5.28 5.04;4.73 5.18 4.95];
assert(isequaln(P.J_actual,P.J+P.Delta_J)&&any(P.Delta_J(:)~=0));
for j=1:4,assert(max(abs(P.J_actual(:,:,j)-diag(actual(j,:))),[],'all')<1e-12);end
s=base_solver_settings(model);
assert(strcmp(s.Solver,'ode45')&&strcmp(s.SolverType,'Variable-step')&&strcmp(s.ZeroCrossControl,'EnableAll')&&strcmp(s.ZeroCrossAlgorithm,'Nonadaptive'));
assert(isequal(str2double({s.StopTime,s.MaxStep,s.RelTol,s.AbsTol}),[360 .001 1e-6 1e-8]));
assert(strcmp(s.SignalLogging,'on')&&strcmp(s.SignalLoggingName,'logsout')&&strcmp(s.OutputOption,'RefineOutputTimes')&&str2double(s.Refine)==1);
proof=[];
if strcmp(id,'Proposed')
    assert(P.m==13&&numel(P.Hhat0)==39&&isequal(P.D,[.168 .144 .120 .072]));
    [rep,proof]=feval(vt,'parameters',P);assert(all(proof.Derived));
else
    rep=feval(vt,'parameters',P);
end
structure=feval(vt,'structure',P);assert(structure.Passed);
if ~isempty(hz)
    assert(P.TTC.f_c_Hz==hz && abs(P.TTC.T_c_s*hz-1)<1e-12 && strcmp(P.profile,'TTC_paper'));
    sem=feval(vt,'semantics',P);assert(sem.Passed&&rep.Passed&&isequal(size(P.comparison_hold0),[23 4]));
end
q=struct('id',id,'model',model,'P',P,'parameters',rep,'proof',proof,'solver',s);
if strcmp(stage,'init'),return,end
if strcmp(stage,'interface')
    test=sim(model,'StopTime','0.05','ReturnWorkspaceOutputs','on');
    for i=1:4
        for name={'sigma','omega','u','u_sat','held'}
            [t,x]=base_signal(test,sprintf('F%d_%s',i,name{1}));assert(abs(t(end)-.05)<1e-9);
        end
        assert(size(x,2)>=10);if ~isempty(hz),assert(size(x,2)==23);end
    end
    base_signal(test,'L_state');fprintf('INTERFACE OK %s %s\n',id,model);return
end
fprintf('FORMAL START %s\n',id);out=sim(model,'ReturnWorkspaceOutputs','on');
R=base_process_output(out,q);
R.eventCheck=feval(vt,'event',out,P);assert(base_check_pass(R.eventCheck),'Event or hold verification failed.');
R.legacyTail=feval(vt,'tail_mean',out,P);assert(istable(R.legacyTail)&&height(R.legacyTail)==4);
if istable(R.eventCheck),assert(isequal(R.eventCheck.EventCount,R.followers(:,3)));end
if strcmp(id,'Proposed')
    R.channel=feval(vt,'channel',out,P,proof);assert(all(R.channel.Passed));
elseif ~isempty(hz)
    assert(isequal(R.events{:}));ts=[1007 83];if hz==.5,ts=[179 14];end
    assert(all(R.followers(:,3:4)==ts,'all')&&all(R.eventCheck.Table.UpdatesIncludingInitial==ts(1)+1));
    hmin=inf;
    for i=1:4
        [~,h]=feval(et,'get_signal',out,sprintf('F%d_h',i));
        hmin=min(hmin,min(h.*P.Gamma(:,i).'-P.TTC.delta(i),[],'all'));
    end
    R.margin=hmin;
end
fprintf('FORMAL DONE %s %s\n',id,mat2str(R.metrics,15));
end

function P=base_inject(P,v,hz)
% Inject physical data before each method derives its own design variables.
for key=fieldnames(v).', P.(key{1})=v.(key{1}); end
if ~isempty(hz), P.TTC.f_c_Hz=hz; end
end
function base_release(d,p,g,m,runs,mfiles)
if bdIsLoaded(m),close_system(m,0);end
cd(d);clear(mfiles{:});Simulink.fileGenControl('setConfig','config',g);path(p);
ids=setdiff(Simulink.sdi.getAllRunIDs,runs);
for j=1:numel(ids)
    obj=Simulink.sdi.getRun(ids(j));
    if strcmp(obj.Model,m),Simulink.sdi.deleteRun(ids(j));end
end
end
function base_clean_work(d)
x=char(java.io.File(d).getCanonicalPath());parent=char(java.io.File(tempdir).getCanonicalPath());
assert(startsWith(lower(x),lower([parent filesep])));if isfolder(x),rmdir(x,'s');end
end
function s=base_solver_settings(m)
s=struct; for key={'Solver','SolverType','StopTime','MaxStep','RelTol','AbsTol','ZeroCrossControl','ZeroCrossAlgorithm','SignalLogging','SignalLoggingName','OutputOption','Refine'}, s.(key{1})=get_param(m,key{1}); end
end
function base_write_text(f,s)
fid=fopen(f,'w','n','UTF-8'); assert(fid>0); c=onCleanup(@()fclose(fid)); fprintf(fid,'%s',s);
end
function [t,x]=base_signal(out,name)
el=out.logsout.getElement(name); assert(~isempty(el),'Missing signal %s',name); ts=el.Values; t=ts.Time(:);
if ts.IsTimeFirst, x=reshape(ts.Data,numel(t),[]); else, x=reshape(ts.Data,[],numel(t)).'; end
assert(all(isfinite(t)) && all(isfinite(x),'all'),'Nonfinite %s',name);
[t,ix]=unique(t,'last'); x=x(ix,:); assert(t(1)==0 && all(diff(t)>0));
end
function y=base_align(t,x,q,kind)
if nargin<4, kind='linear'; end
assert(min(q)>=t(1)-1e-9 && max(q)<=t(end)+1e-9); y=interp1(t,x,min(max(q,t(1)),t(end)),kind);
end
function R=base_process_output(out,q)
R=struct('id',q.id,'failed',false,'P',q.P,'model',q.model,'solver',q.solver);
[tl,L_state]=base_signal(out,'L_state'); assert(abs(tl(end)-360)<1e-9 && size(L_state,2)>=6);
raw=cell(4,1); events=cell(4,1); followers=zeros(4,10); axisMAE=zeros(4,6); audit=zeros(4,7);
timeAxes=cell(4,2);
for i=1:4
    s=struct; for name={'sigma','omega','u','u_sat','held'}, key=name{1}; [s.([key 'T']),s.(key)]=base_signal(out,sprintf('F%d_%s',i,key)); assert(abs(s.([key 'T'])(end)-360)<1e-9); end
    assert(size(s.sigma,2)==3 && size(s.omega,2)==3 && size(s.u_sat,2)==3);
    s.epsilon_sigma=s.sigma-base_align(tl,L_state(:,1:3),s.sigmaT); s.epsilon_omega=s.omega-base_align(tl,L_state(:,4:6),s.omegaT);
    e=s.held(:,10); assert(all(diff(e)>=-1e-9),'Nonmonotonic event clock');
    assert(all(e<=s.heldT+1e-7)); e=unique(e(e>0 & e<=360)); events{i}=e;
    int=diff([0;e]); tail=e(e>330); gap=max(diff([330;tail;360]));
    if isempty(int), mini=NaN; medi=NaN; else, mini=min(int); medi=median(int); end
    ts=unique([330;s.sigmaT(s.sigmaT>330);360]); tw=unique([330;s.omegaT(s.omegaT>330);360]);
    MAE_sigma_30=trapz(ts,abs(base_align(s.sigmaT,s.epsilon_sigma,ts)))/30; MAE_omega_30=trapz(tw,abs(base_align(s.omegaT,s.epsilon_omega,tw)))/30;
    J_u2=trapz(s.u_satT,sum(s.u_sat.^2,2)); SatAnyAxisRatio=trapz(s.uT,double(max(abs(s.u),[],2)>q.P.u_max+1e-10))/360;
    assert(max(abs(s.u_sat),[],'all')<=q.P.u_max+1e-10,'Applied torque exceeds bound');
    followers(i,:)=[mean(MAE_sigma_30) mean(MAE_omega_30) numel(e) numel(tail) mini medi gap J_u2 SatAnyAxisRatio max(abs(s.u_sat),[],'all')]; axisMAE(i,:)=[MAE_sigma_30 MAE_omega_30];
    timeAxes(i,:)={s.sigmaT,s.omegaT};
    % The event vector and integrals above now contain all required hold
    % and command information. Release their large temporary arrays.
    raw{i}=rmfield(s,{'sigma','omega','held','heldT','u','uT'});
    clear s
    if strcmp(q.id,'Proposed')
        [~,h]=base_signal(out,sprintf('F%d_h',i)); [~,lam]=base_signal(out,sprintf('F%d_lambda',i));
        [~,zeta]=base_signal(out,sprintf('F%d_zeta',i)); [~,delta]=base_signal(out,sprintf('F%d_delta_2',i));
        [~,H]=base_signal(out,sprintf('F%d_H_hat_vec',i)); assert(size(H,2)==39);
        audit(i,:)=[min(h,[],'all') min(lam,[],'all') max(lam,[],'all') min(zeta,[],'all') min(delta,[],'all') max(delta,[],'all') size(H,2)];
        clear H h lam zeta delta
    end
end
t=unique([0;330;360;vertcat(timeAxes{:})]); epsilon_sigma=zeros(numel(t),12); epsilon_omega=epsilon_sigma; torque=epsilon_sigma;
for i=1:4, ix=(i-1)*3+(1:3); s=raw{i}; epsilon_sigma(:,ix)=base_align(s.sigmaT,s.epsilon_sigma,t); epsilon_omega(:,ix)=base_align(s.omegaT,s.epsilon_omega,t); torque(:,ix)=base_align(s.u_satT,s.u_sat,t); end
R.rawRows=cellfun(@numel,timeAxes(:,1));
clear raw s timeAxes
norm_sigma=zeros(numel(t),4); norm_omega=norm_sigma; for i=1:4, ix=(i-1)*3+(1:3); norm_sigma(:,i)=vecnorm(epsilon_sigma(:,ix),2,2); norm_omega(:,i)=vecnorm(epsilon_omega(:,ix),2,2); end
bad=any(norm_sigma>0.01 | norm_omega>0.01,2); last=find(bad,1,'last');
if isempty(last), settle=0; elseif last==numel(t), settle=NaN; else, settle=t(last+1); end
% Preserve native extrema in every 0.1 s bin and samples nearest the 0.05 s grid.
idx=unique([base_nearest(t,(0:0.05:360).');base_peak_indices(t,[epsilon_sigma epsilon_omega torque mean(norm_sigma,2) mean(norm_omega,2)])]);
R.plotT=t(idx);
if strcmp(q.id,'Proposed')
    R.epsilon_sigma=epsilon_sigma(idx,:);
    R.epsilon_omega=epsilon_omega(idx,:);
    R.u_sat=torque(idx,:);
end
% The union of retained nodes gives the comparison grid.
% Align Proposed and TTC from full trajectories, DEFTC and AETC from retained nodes.
if ismember(q.id,{'Proposed','TTC_2p8Hz','TTC_0p5Hz'})
    R.groupT=t;R.group=[mean(norm_sigma,2) mean(norm_omega,2)];
else
    R.groupT=t(idx);R.group=[mean(norm_sigma(idx,:),2) mean(norm_omega(idx,:),2)];
end
R.followers=followers; R.axisMAE=axisMAE; R.events=events; R.audit=audit;
R.metrics=[mean(followers(:,1)) mean(followers(:,2)) settle sum(followers(:,3)) sum(followers(:,3))/(4*360) mean(followers(:,9)) sum(followers(:,8))];
R.endTime=t(end);
R.tailCounts=followers(:,4); R.maxNorm=[max(norm_sigma,[],'all') max(norm_omega,[],'all')];
end
function ix=base_nearest(t,q)
ix=interp1(t,(1:numel(t)).',q,'nearest');
end
function indices=base_peak_indices(t,x)
% Each native output sample is eligible for the extrema selection.
bin=min(floor(t*10)+1,3601); starts=[1;find(diff(bin)>0)+1]; ends=[starts(2:end)-1;numel(t)];
indices=zeros(numel(starts)*size(x,2)*2,1); p=0;
for k=1:numel(starts), range=starts(k):ends(k); [~,lo]=min(x(range,:),[],1); [~,hi]=max(x(range,:),[],1); ids=[lo hi]+starts(k)-1; indices(p+(1:numel(ids)))=ids; p=p+numel(ids); end
indices=unique(indices(1:p));
end

function [books,sections,fields,columns]=base_catalog()
% Canonical workbook and worksheet schema shared by export, readback and replay.
books={ ...
    'Common_Environment_and_Numerics', ...
    'Table_01_Controller_and_Triggering_Parameters', ...
    'Comparison_Method_Parameters', ...
    'Figure_03_MRP_Attitude_Tracking_Errors', ...
    'Figure_04_Angular_Velocity_Tracking_Errors', ...
    'Figure_05_Saturated_Control_Torques', ...
    'Figure_06_Triggering_Times', ...
    'Figure_07_Group_MRP_Error_Norm', ...
    'Figure_08_Group_Angular_Velocity_Error_Norm', ...
    'Figure_09_Cumulative_Updates', ...
    'Table_02_Baseline_Performance', ...
    'Follower_Updates'};
sections=[repmat({'4.1'},1,3),repmat({'4.2'},1,4),repmat({'4.3'},1,5)];
fields=[repmat({'parameters'},1,3),repmat({'proposed'},1,4),repmat({'comparison'},1,5)];
columns=cell(size(books));
columns{1}.Summary={'Variable','Meaning','ValueOrExpression','Unit','Source'};
columns{1}.Topology={'Parameter','Value','Module','Row','Column', ...
    'Page','Unit','Source'};
columns{1}.InitialStates=columns{1}.Topology;
columns{1}.Inertia=columns{1}.Topology;
columns{1}.ActuatorFault=columns{1}.Topology;
columns{1}.Bias=columns{1}.Topology;
columns{1}.Disturbance=columns{1}.Topology;
columns{1}.Leader=columns{1}.Topology;
columns{1}.Numerics={'Method','SolverField','Setting'};
columns{1}.Notes={'Notes'};
columns{1}.InertiaByMethod={'Method','Parameter','Value','Module','Row', ...
    'Column','Page','Unit','Source'};
columns{2}.OnlineParameters=columns{1}.Topology;
columns{2}.ProofAndChecks=columns{1}.Topology;
columns{2}.DerivedValues=columns{1}.Topology;
columns{2}.Lyapunov={'Follower','c_e','a_s','a_e','a_H', ...
    'a_v','a_zeta','Positive','alpha','g_snapshot'};
columns{2}.RuntimeAudit={'Follower','Min_h','Min_lambda','Max_lambda','Min_zeta', ...
    'Min_delta_2','Max_delta_2','WeightDimension','D','L', ...
    'U','L_req','MinLambdaOverD','MarginLow','MarginHigh', ...
    'ChannelPassed'};
columns{2}.Notes=columns{1}.Notes;
columns{2}.EventAudit={'Follower','EventCount','MaxResetError','MaxEventTimeError','OffEventChanges', ...
    'MissingPulse','StrayPulseSamples','Passed','MaxSnapshotResetError','OffEventSnapshotChanges', ...
    'MaxPostResetError','MaxTriggerFormulaError'};
columns{3}.Summary={'Method','ControlParameters','TriggerParametersOrPeriod','SourceAndAdaptation'};
columns{3}.DEFTC=columns{1}.Topology;
columns{3}.Checks_DEFTC={'Check','Passed','Detail'};
columns{3}.Checks_DEFTC_Paper={'Check','Matched','Detail'};
columns{3}.AETC=columns{1}.Topology;
columns{3}.Checks_AETC={'Follower','RiccatiResidual','NominalClosedLoopAbscissa','InitialGainMargin','InitialPeakTorque', ...
    'InitialMinH','Positive'};
columns{3}.TTC_2p8Hz=columns{1}.Topology;
columns{3}.Checks_TTC_2p8Hz=columns{3}.Checks_DEFTC;
columns{3}.TTC_0p5Hz=columns{1}.Topology;
columns{3}.Checks_TTC_0p5Hz=columns{3}.Checks_DEFTC;
columns{3}.Notes=columns{1}.Notes;
columns{3}.Event_DEFTC={'OffEventHoldChanges','OffEventControlChanges','ControlHoldError','ResetPacketError','TriggerFormulaError', ...
    'ZeroFlagErrors','MinChi','Passed'};
columns{3}.Event_DEFTC_Topology={'Follower','LatestAverageError','FrozenE1Error','FrozenE2Error','EventNeighborError', ...
    'AsyncNeighborUpdates','InitialStateError','LeaderReferenceError','EnvironmentPaperError','Passed'};
columns{3}.Event_AETC={'Follower','EventCount','MaxResetError','MaxEventTimeError','OffEventChanges', ...
    'MissingPulse','StrayPulseSamples','Passed','CurrentResidualError','SampleResidualError', ...
    'MaxTriggerFormulaError','QuadraticError','TriggerLogicMismatches','ControlFormulaError','OffEventBroadcastChanges', ...
    'MinGainIncrement','MaxAdaptiveGain','ControlGainError','AdaptationLawError','GainResetJump', ...
    'BetweenEventControlChanges','SaturationFormulaError','EventsFromF','EventsFromG','EventsFromR', ...
    'UnattributedEvents','IntervalsBelow10ns','NearEventsWithNeighborCacheJump','NearEventsWithDuplicateAETCSnapshot','BoundaryOnlyEvents', ...
    'AllActiveSignalsFinite'};
columns{3}.Event_TTC_2p8Hz={'UpdatesIncludingInitial','MinUpdateInterval','MaxUpdateInterval','OffPeriodHoldChanges','OffPeriodControlChanges', ...
    'ControlHoldError','ResetPacketError','TTCControlLawError','ClockAlignmentError','SynchronizationError', ...
    'UpdateCountError','Passed'};
columns{3}.Event_TTC_2p8Hz_Topology={'Follower','LatestAverageError','CurrentE1Error','CurrentE2Error','EventNeighborError', ...
    'AsyncNeighborUpdates','InitialStateError','LeaderReferenceError','EnvironmentPaperError','Passed'};
columns{3}.Event_TTC_0p5Hz=columns{3}.Event_TTC_2p8Hz;
columns{3}.Event_TTC_0p5Hz_Topology=columns{3}.Event_TTC_2p8Hz_Topology;
columns{4}.PlotData={'Time_s','F1_epsilon_sigma_x','F1_epsilon_sigma_y','F1_epsilon_sigma_z','F2_epsilon_sigma_x', ...
    'F2_epsilon_sigma_y','F2_epsilon_sigma_z','F3_epsilon_sigma_x','F3_epsilon_sigma_y','F3_epsilon_sigma_z', ...
    'F4_epsilon_sigma_x','F4_epsilon_sigma_y','F4_epsilon_sigma_z'};
columns{4}.Notes=columns{1}.Notes;
columns{5}.PlotData={'Time_s','F1_epsilon_omega_x','F1_epsilon_omega_y','F1_epsilon_omega_z','F2_epsilon_omega_x', ...
    'F2_epsilon_omega_y','F2_epsilon_omega_z','F3_epsilon_omega_x','F3_epsilon_omega_y','F3_epsilon_omega_z', ...
    'F4_epsilon_omega_x','F4_epsilon_omega_y','F4_epsilon_omega_z'};
columns{5}.Notes=columns{1}.Notes;
columns{6}.PlotData={'Time_s','F1_u_sat_x','F1_u_sat_y','F1_u_sat_z','F2_u_sat_x', ...
    'F2_u_sat_y','F2_u_sat_z','F3_u_sat_x','F3_u_sat_y','F3_u_sat_z', ...
    'F4_u_sat_x','F4_u_sat_y','F4_u_sat_z','UpperLimit','LowerLimit'};
columns{6}.Notes=columns{1}.Notes;
columns{7}.EventTimes={'Method','Follower','EventTime_s','Interval_s','IsTail30'};
columns{7}.PlotData={'EventTime_s','Follower'};
columns{7}.Notes=columns{1}.Notes;
columns{8}.PlotData={'Time_s','Proposed','DEFTC','AETC','TTC_2p8Hz', ...
    'TTC_0p5Hz'};
columns{8}.Notes=columns{1}.Notes;
columns{9}.PlotData=columns{8}.PlotData;
columns{9}.Notes=columns{1}.Notes;
columns{10}.PlotData=columns{8}.PlotData;
columns{10}.Notes=columns{1}.Notes;
columns{10}.EventTimes=columns{7}.EventTimes;
columns{11}.Summary={'Method','MAE_sigma_30','MAE_omega_30_rad_s','SettlingTime_s','Updates', ...
    'UpdateRate_Hz','SatAnyAxisRatio','J_u2_N2m2s'};
columns{11}.FollowerDetails={'Method','Follower','MAE_sigma_30','MAE_omega_30_rad_s','J_u2_N2m2s', ...
    'SatAnyAxisRatio','Max_u_sat_Nm'};
columns{11}.AxisMAE={'Method','Follower','MRP_x','MRP_y','MRP_z', ...
    'Omega_x_rad_s','Omega_y_rad_s','Omega_z_rad_s'};
columns{11}.MetricDefinitions={'Metric','DefinitionAndUnit'};
columns{11}.Notes=columns{1}.Notes;
columns{11}.OriginalTailCheck_DEFTC={'Follower','MeanAbsMRP','MeanAbsOmega'};
columns{11}.OriginalTailCheck_AETC={'Follower','MeanAbsMRPError','MeanAbsOmegaError','MeanAbsMRPAxis1','MeanAbsMRPAxis2', ...
    'MeanAbsMRPAxis3','MeanAbsOmegaAxis1','MeanAbsOmegaAxis2','MeanAbsOmegaAxis3'};
columns{12}.FollowerDetails={'Method','Follower','Updates','TailUpdates','MinInterval_s', ...
    'MedianInterval_s','TailMaxGap_s'};
columns{12}.TotalSummary={'Method','TotalUpdates','MaxFollowerUpdates','MinFollowerUpdates','UpdateCV', ...
    'Final30Updates','TailMaxGap_s'};
columns{12}.EventTimes=columns{7}.EventTimes;
columns{12}.Notes=columns{1}.Notes;
end

function base_export(cfg,registry,plans,R,token)
[books,secs,~,schema]=base_catalog();
files=cellfun(@(s,n)fullfile(cfg.results,s,[n '.xlsx']),secs,books,'UniformOutput',false);
ids={registry.id};
P=plans.Proposed.P;
% Full replacement avoids carrying obsolete rows or worksheets into a new batch.
summary={ ...
 'P.stop_time','Integration time',P.stop_time,'s','Verified for all configurations'; ...
 'P.max_step','Maximum ode45 step',P.max_step,'s','Independent of the update interval'; ...
 'P.rel_tol','Relative tolerance',P.rel_tol,'1','Shared solver setting'; ...
 'P.abs_tol','Absolute tolerance',P.abs_tol,'1','Shared solver setting'; ...
 'P.mean_recorded_length','Final evaluation window',P.mean_recorded_length,'s','330 to 360 s'; ...
 'P.u_max','Per-axis torque limit',P.u_max,'N m','Shared actuator limit'; ...
 'P.A / P.B','Communication and leader pinning','Topology','1','Rows receive and columns transmit'; ...
 'P.J / P.Delta_J / P.J_actual','Nominal inertia, uncertainty and actual inertia','Inertia and InertiaByMethod','kg m^2','J_actual = J + Delta_J'; ...
 'F1 F2 F3 F4','Column and inertia page order','Followers 1 to 4','1','The same ordering applies to each method'; ...
 'Leader angular velocity','Inverse MRP kinematics','omega_d = 4 inv(G(sigma_d)) dot_sigma_d, G(sigma) = (1 - sigma^T sigma) I + 2 skew(sigma) + 2 sigma sigma^T','rad/s','Reference trajectory of L'};
base_cells(files{1},schema{1},'Summary',summary,true);
groups={{'A','B','d'},'Topology';{'Sigma_0','Omega_0'},'InitialStates';{'J','Delta_J','J_actual'},'Inertia';{'Gamma'},'ActuatorFault'; ...
 {'U_b0','U_ba','nu_b','phi_b'},'Bias';{'D_0_dist','D_a_dist','nu_d','phi_d'},'Disturbance'; ...
 {'leader_offset','leader_amp','leader_freq','leader_phase','sigma_d','omega_d'},'Leader'};
for j=1:size(groups,1)
    base_cells(files{1},schema{1},groups{j,2},base_parameters(P,groups{j,1}));
end
inertia=cell(0,9); solver=cell(0,3);
for k=1:numel(ids)
    id=ids{k};
    r=base_parameters(plans.(id).P,{'J','Delta_J','J_actual'});
    inertia=[inertia;repmat({id},size(r,1),1),r]; %#ok<AGROW>
    settings=plans.(id).solver;
    for key=fieldnames(settings).'
        solver(end+1,:)={id,key{1},settings.(key{1})}; %#ok<AGROW>
    end
end
base_cells(files{1},schema{1},'Numerics',solver);
base_cells(files{1},schema{1},'Notes',{'Every configuration uses the same nonzero inertia uncertainty.'; ...
 'InertiaByMethod lists the nominal inertia, uncertainty and actual inertia for each method.'; ...
 'Physical parameters and solver settings were read from the model workspace and model configuration.'; ...
 'Each signal retains its own time axis. At duplicate times the last value is used.'; ...
 'The actuator bias and disturbance each contain constant and sinusoidal terms, with angular frequencies in rad/s and phases in rad.'; ...
 'The reference uses sine on axes x and z and cosine on axis y.'; ...
 ['ExperimentID ' cfg.experimentID];['Baseline batch ' token]; ...
 sprintf('TTC_2p8Hz minimum Gamma h minus delta %.17g',R.TTC_2p8Hz.margin); ...
 sprintf('TTC_0p5Hz minimum Gamma h minus delta %.17g',R.TTC_0p5Hz.margin); ...
 sprintf('Proposed offline proof passed %d',plans.Proposed.proof.Passed)});
base_cells(files{1},schema{1},'InertiaByMethod',inertia);
online={'r','k1','epsilon_r','u_max','p','m','xmax','nn_enabled','Theta_gain','l_H','Hhat0','xi','gamma_v','vhat0', ...
    'beta1','beta2','beta3','kappa','delta_1','c_delta','mu_1','k_delta','epsilon_delta','epsilon_t','lambda_q','zeta_0','event_enabled','h_des','D'};
proofKeys={'eta','eps_H','eps_v','h_required','lambda_lower','lambda_upper','lambda0','rho_lambda','j_lower','j_upper','barPhi','bar_delta2', ...
    'Gamma0','D0','L_fraction','L','U','L_req','c_channel','theta_s','nu_H','lambda0_proof','rho_lambda_ub'};
base_cells(files{2},schema{2},'OnlineParameters',base_parameters(P,online),true);
base_cells(files{2},schema{2},'ProofAndChecks',base_parameters(P,proofKeys));
base_cells(files{2},schema{2},'DerivedValues',base_parameters(P,{'N','d','m','barPhi','bar_delta2','Hhat0','e10','e20','s0','q0','J_actual'}));
lyap=plans.Proposed.parameters; proof=plans.Proposed.proof;
lyap.alpha=proof.alpha(:); lyap.g_snapshot=proof.g_snapshot(:);
base_report(lyap,files{2},schema{2},'Lyapunov');
ch=R.Proposed.channel;
v=[R.Proposed.audit P.D(:) P.L(:) P.U(:) P.L_req(:) ch.MinLambdaOverD ch.MarginLow ch.MarginHigh];
base_cells(files{2},schema{2},'RuntimeAudit',[cellstr(compose("F%d",(1:4)')),num2cell(v),num2cell(logical(ch.Passed))]);
base_cells(files{2},schema{2},'Notes',{'D is fixed for the run after evaluating the actual effectiveness of each follower.'; ...
 'h_des is a design ratio. Runtime checks use the physical limits, L_req and U for every channel.'; ...
 'Initial states and local neighbor snapshots correspond to the current reference and topology.'; ...
 'Lyapunov, RuntimeAudit and EventAudit record the design, channel and event checks.'; ...
 'Row, Column and Page use MATLAB indexing.'});
base_report(R.Proposed.eventCheck,files{2},schema{2},'EventAudit');
other=ids(~strcmp(ids,'Proposed'));
summary=cell(numel(other),4);
for k=1:numel(other)
    id=other{k}; B=plans.(id).P;
    switch id
        case 'DEFTC'
            control=sprintf('r=%g, k1=%s, k2=%s',B.DEFTC.r,mat2str(B.DEFTC.k1),mat2str(B.DEFTC.k2));
            trigger='Dynamic event triggering with the implemented regularization parameter';
            citation='Xie et al. (2024)';
        case 'AETC'
            control='See AETC for the Riccati and adaptation parameters';
            trigger='Adaptive event triggering with a continuous boundary layer';
            citation='Li et al. (2021)';
        otherwise
            control=sprintf('r_c=%g, k_1c=%s, k_2c=%s',B.TTC.r_c,mat2str(B.TTC.k_1c),mat2str(B.TTC.k_2c));
            trigger=sprintf('Periodic sampling at %g Hz with a period of %.17g s',B.TTC.f_c_Hz,B.TTC.T_c_s);
            citation='Xie et al. (2024), Eq. (31)';
    end
    summary(k,:)={id,control,trigger,[citation ' adapted to MRP dynamics with saturation, actuator faults and J_actual = J + Delta_J']};
end
base_cells(files{3},schema{3},'Summary',summary,true);
for k=1:numel(other)
    id=other{k}; B=plans.(id);
    base_cells(files{3},schema{3},id,base_parameters(B.P,fieldnames(B.P)));
    base_report(B.parameters,files{3},schema{3},['Checks_' id]);
end
base_cells(files{3},schema{3},'Notes',{'The TTC variants differ only in sampling frequency and period.'; ...
 'Both evaluate Eq. (31) at the sampling instants using current neighbor information and hold the resulting torque.'; ...
 'The DEFTC paper match and parameter validation are separate diagnostics.'; ...
 'Method sheets list actual workspace parameters. N/A indicates a parameter outside the scope of that method.'});
for k=1:numel(other)
    id=other{k};
    base_report(R.(id).eventCheck,files{3},schema{3},['Event_' id]);
end
base_export_figures(files,schema,R,ids);
base_export_metrics(files,schema,R,ids);
end

function base_cells(file,schema,sheet,cells,fresh)
assert(size(cells,2)==numel(schema.(sheet)),'Column mismatch in %s.',sheet);
mode='overwritesheet';
if nargin>4 && fresh, mode='replacefile'; end
writecell([schema.(sheet);cells],file,'Sheet',sheet,'WriteMode',mode,'AutoFitWidth',false);
end

function base_report(r,file,schema,sheet)
if istable(r)
    cells=table2cell(r);
    if ~isempty(r.Properties.RowNames)
        cells=[r.Properties.RowNames,cells];
    end
    base_cells(file,schema,sheet,cells);
else
    assert(isstruct(r) && isfield(r,'Table'),'Missing validation table for %s.',sheet);
    base_cells(file,schema,sheet,table2cell(r.Table));
    if isfield(r,'PaperTable'), base_report(r.PaperTable,file,schema,[sheet '_Paper']); end
    if isfield(r,'Topology'), base_report(r.Topology,file,schema,[sheet '_Topology']); end
end
end

function rows=base_parameters(P,names)
rows=cell(0,8);
for k=1:numel(names)
    key=names{k};
    if ~isfield(P,key)
        rows(end+1,:)={['P.' key],'N/A','Not applicable',0,0,0,'-','Run configuration'}; %#ok<AGROW>
        continue
    end
    x=P.(key);
    if isstruct(x)
        subrows=base_parameters(x,fieldnames(x));
        for j=1:size(subrows,1), subrows{j,1}=['P.' key subrows{j,1}(2:end)]; end
        rows=[rows;subrows]; %#ok<AGROW>
        continue
    end
    [unit,module]=base_units(key);
    if isfield(P,'D') && ismember(key,{'lambda_lower','lambda_upper','lambda0','rho_lambda','h_required'})
        module='Compatibility field for readback';
    end
    if isnumeric(x) || islogical(x)
        sz=size(x); sz(end+1:3)=1;
        for j=1:numel(x)
            [a,b,c]=ind2sub(sz,j);
            rows(end+1,:)={['P.' key],double(x(j)),module,a,b,c,unit,'Model workspace, F1 to F4 in column or page order'}; %#ok<AGROW>
        end
    else
        rows(end+1,:)={['P.' key],char(string(x)),module,1,1,1,unit,'Run configuration'}; %#ok<AGROW>
    end
end
end

function [unit,module]=base_units(key)
unit='1 (dimensionless or design coefficient)'; module='Control and derived parameters';
if contains(key,'J'), unit='kg m^2'; module='Spacecraft dynamics'; end
if ismember(key,{'Omega_0','omega_d','e20','s0','nu_d','nu_b','leader_freq'}), unit='rad/s'; end
if strcmp(key,'lambda_q'), unit='1/s'; end
if strcmp(key,'epsilon_r'), unit='Normalized regularization parameter'; end
if ismember(key,{'j_lower','j_upper'}), unit='kg m^2'; end
if ismember(key,{'mu','U_b0','U_ba','D_0_dist','D_a_dist'}), unit='N m'; end
if ismember(key,{'Sigma_0','sigma_d'}), unit='MRP (dimensionless)'; end
if ismember(key,{'U_b0','U_ba','D_0_dist','D_a_dist','nu_b','phi_b','nu_d','phi_d'}), module='Actuator fault and disturbance'; end
if ismember(key,{'phi_b','phi_d','leader_phase'}), unit='rad'; end
if contains(key,'leader'), module='Reference trajectory'; end
if contains(key,'time') || contains(key,'step') || strcmp(key,'mean_recorded_length'), unit='s'; module='Solver and statistics'; end
if strcmp(key,'f_c_Hz'), unit='Hz'; module='Periodic sampling'; end
if strcmp(key,'T_c_s'), unit='s'; module='Periodic sampling'; end
if ismember(key,{'eta','eps_H','eps_v','j_lower','j_upper','barPhi','bar_delta2','h_required','lambda0','rho_lambda','lambda_upper'}), module='Offline proof and validation'; end
if strcmp(key,'lambda_lower'),module='Channel lower bound';end
if ismember(key,{'D','h_des'}),module='Robust denominator fixed for the run';end
if ismember(key,{'Gamma0','D0','L_fraction','L','U','L_req','c_channel','theta_s','nu_H','lambda0_proof','rho_lambda_ub'}),module='Offline proof and channel checks';end
if ismember(key,{'Theta_gain','l_H','Hhat0','p','m','xmax','nn_enabled'}), module='Online Chebyshev neural network'; end
if ismember(key,{'beta1','beta2','beta3','kappa','delta_1','c_delta','mu_1','k_delta','epsilon_delta','epsilon_t','lambda_q','zeta_0','event_enabled'}), module='Dynamic event triggering'; end
if strcmp(key,'u_max'), unit='N m'; module='Per-axis input saturation'; end
end

function E=base_events(R,ids)
blocks=cell(numel(ids),4);
for k=1:numel(ids)
    id=ids{k};
    for i=1:4
        e=R.(id).events{i};
        blocks{k,i}=[repmat({id,i},numel(e),1),num2cell([e,diff([0;e])]),num2cell(e>330)];
    end
end
blocks=blocks.';
E=vertcat(blocks{:});
end

function base_plotdata(file,schema,x,notes)
assert(size(x,2)==numel(schema.PlotData));
writecell(schema.PlotData,file,'Sheet','PlotData','WriteMode','replacefile','AutoFitWidth',false);
writematrix(x,file,'Sheet','PlotData','Range','A2','AutoFitWidth',false);
base_cells(file,schema,'Notes',notes);
end

function base_export_figures(files,schema,R,ids)
r=R.Proposed;
sampleNotes={'Direct error relative to the simultaneous reference L, without smoothing.'; ...
    'F1 to F4 identify followers and x, y and z identify components. Time_s is in seconds.'; ...
    'The grid includes native extrema from each 0.1 s bin and the samples nearest the 0.05 s grid.'};
base_plotdata(files{4},schema{4},[r.plotT r.epsilon_sigma],[{'MRP attitude tracking error (dimensionless)'};sampleNotes]);
base_plotdata(files{5},schema{5},[r.plotT r.epsilon_omega],[{'Angular velocity tracking error (rad/s)'};sampleNotes]);
limits=r.P.u_max*ones(numel(r.plotT),1);
base_plotdata(files{6},schema{6},[r.plotT r.u_sat limits -limits], ...
    {'Saturated control torque (N m) and the per-axis limits.'; ...
    'The curves use the logged saturated actuator output for F1 through F4.'; ...
    'The plotted samples preserve extrema without smoothing.'});
E=base_events(R,{'Proposed'});
base_cells(files{7},schema{7},'EventTimes',E,true);
base_cells(files{7},schema{7},'PlotData',E(:,[3 2]));
base_cells(files{7},schema{7},'Notes',{'Distinct update times from column 10 of held, excluding initialization.'; ...
    'Intervals start at time zero. The final window is 330 < t <= 360 s.'});
grids=cellfun(@(id)R.(id).plotT,ids,'UniformOutput',false);
t=unique(vertcat(grids{:}));
labels={'Group-average MRP attitude tracking error norm','Group-average angular velocity tracking error norm (rad/s)'};
for g=1:2
    x=zeros(numel(t),numel(ids));
    for k=1:numel(ids)
        r=R.(ids{k});
        x(:,k)=base_align(r.groupT,r.group(:,g),t);
    end
    base_plotdata(files{7+g},schema{7+g},[t x],{labels{g}; ...
        'Mean of the four Euclidean norms of the direct tracking errors relative to L.'; ...
        'MRPs are dimensionless. Angular velocity is in rad/s and time is in seconds.'; ...
        'All methods use the same nonzero inertia uncertainty.'; ...
        'The 0 to 360 s data include the full 330 to 360 s detail, including values above the magnified view.'; ...
        'The common grid combines retained nodes. Proposed and TTC use full trajectories for alignment. DEFTC and AETC interpolate between retained nodes.'});
end
E=base_events(R,ids);
t=unique([0;cell2mat(E(:,3));360]);
x=zeros(numel(t),numel(ids));
for k=1:numel(ids)
    e=sort(vertcat(R.(ids{k}).events{:}));
    x(:,k)=cumsum(histcounts(e,[-Inf;t(2:end);Inf]).');
    assert(x(end,k)==R.(ids{k}).metrics(4));
end
base_plotdata(files{10},schema{10},[t x],{'Cumulative update count across all followers. Time zero is excluded.'; ...
    'PlotData contains the union of all event times and the two boundary times. EventTimes retains simultaneous updates for distinct followers.'});
base_cells(files{10},schema{10},'EventTimes',E);
end

function base_export_metrics(files,schema,R,ids)
rows=cell(5,8); details=cell(20,7); axesMAE=cell(20,8); behavior=cell(20,7); total=cell(5,7);
for k=1:numel(ids)
    id=ids{k}; r=R.(id);
    rows(k,:)=[{id},num2cell(r.metrics)];
    if isnan(r.metrics(3)),rows{k,4}='N/A (thresholds not met)';end
    for i=1:4
        v=r.followers(i,:); j=4*(k-1)+i; label={id,sprintf('F%d',i)};
        details(j,:)=[label,num2cell(v([1 2 8 9 10]))];
        axesMAE(j,:)=[label,num2cell(r.axisMAE(i,:))];
        behavior(j,:)=[label,num2cell(v(3:7))];
    end
    n=r.followers(:,3);
    total(k,:)=[{id},num2cell([sum(n) max(n) min(n) std(n,1)/mean(n) sum(r.followers(:,4)) max(r.followers(:,7))])];
end
defs={'MAE_sigma_30','Integrate the absolute MRP tracking error over the final 30 s and divide the sum over 12 components by 360. The result is dimensionless.'; ...
 'MAE_omega_30_rad_s','Apply the same integral to angular velocity tracking errors in rad/s.'; ...
 'E_sigma / E_omega','Mean Euclidean norm of the direct errors of F1 to F4 relative to L.'; ...
 'SettlingTime_s','First sample after the final violation of the bounds 0.01 and 0.01 rad/s for all followers. N/A indicates no sustained convergence.'; ...
 'Updates / UpdateRate_Hz','Distinct held timestamps in (0,360] for each follower. The average rate equals total updates divided by 1440 s.'; ...
 'SatAnyAxisRatio','Mean fraction of time for which any component of the unsaturated command exceeds the limit by more than 1e-10 N m.'; ...
 'J_u2_N2m2s','Integral over 360 s of the squared saturated torques summed over all channels, in N^2 m^2 s.'; ...
 'Integration','Use the last value at repeated times, align the reference linearly, insert the 330 and 360 s boundaries and use trapezoidal integration on native time axes.'; ...
 'Intervals','Include the first interval from zero and both endpoints when finding the longest gap in the final 30 s. Tail events satisfy 330 < t <= 360 s.'};
base_cells(files{11},schema{11},'Summary',rows,true);
base_cells(files{11},schema{11},'FollowerDetails',details);
base_cells(files{11},schema{11},'AxisMAE',axesMAE);
base_cells(files{11},schema{11},'MetricDefinitions',defs);
base_cells(files{11},schema{11},'Notes',{'All methods use the same nonzero inertia uncertainty. See InertiaByMethod.'; ...
    'Metrics use the native signal time axes of each method.'});
for id={'DEFTC','AETC'}
    base_report(R.(id{1}).legacyTail,files{11},schema{11},['OriginalTailCheck_' id{1}]);
end
base_cells(files{12},schema{12},'FollowerDetails',behavior,true);
base_cells(files{12},schema{12},'TotalSummary',total);
base_cells(files{12},schema{12},'EventTimes',base_events(R,ids));
base_cells(files{12},schema{12},'Notes',defs(:,2));
end

function out=base_read(cfg,registry,R)
% Small sheets retain their mixed cells. Numeric curves and long event lists
% are read as tables to avoid retaining millions of boxed scalar values.
[books,sections,fields,columns]=base_catalog();
for section={'4.1','4.2','4.3'}
    files=dir(fullfile(cfg.results,section{1},'*.xlsx'));
    expected=strcat(books(strcmp(sections,section{1})),'.xlsx');
    assert(isequal(sort({files.name}),sort(expected)),'Unexpected workbooks in section %s.',section{1});
end
out=struct('parameters',struct(),'proposed',struct(),'comparison',struct());
for j=1:numel(books)
    book=books{j}; file=fullfile(cfg.results,sections{j},[book '.xlsx']);
    tabs=cellstr(sheetnames(file));
    expected=fieldnames(columns{j});
    assert(isequal(sort(tabs(:)),sort(expected(:))),'Unexpected worksheet names in %s.',book);
    for k=1:numel(expected)
        tab=expected{k}; headers=columns{j}.(tab);
        if ismember(tab,{'EventTimes','PlotData'})
            A=readtable(file,'Sheet',tab,'VariableNamingRule','preserve','TextType','string','ReadVariableNames',true);
            assert(height(A)>0 && isequal(A.Properties.VariableNames,headers),'Invalid columns in %s/%s.',book,tab);
            if strcmp(tab,'EventTimes')
                A.Method=string(A.Method);
                A.IsTail30=logical(A.IsTail30);
            else
                assert(all(isfinite(A{:,:}),'all'),'Nonfinite plot data in %s.',book);
                if ismember('Time_s',headers)
                    assert(A.Time_s(1)==0 && A.Time_s(end)==360 && all(diff(A.Time_s)>0),'Invalid time axis in %s.',book);
                end
            end
        else
            A=readcell(file,'Sheet',tab);
            assert(size(A,1)>1 && isequal(A(1,:),headers),'Invalid columns in %s/%s.',book,tab);
        end
        out.(fields{j}).(book).(tab)=A;
    end
end
notes=string(out.parameters.Common_Environment_and_Numerics.Notes(:,1));
reference='e35060ace6818c3883f083bc8c6dc6763b0f570dafa4e5585ab0617d728ff188';
if any(contains(notes,reference))
    assert(isempty(R),'A new baseline run cannot use an archived reference as its output.');
    out.parameters.source='Reference archive';
    out.parameters.experimentID=reference;
else
    tag=extractAfter(notes(startsWith(notes,'ExperimentID ')),'ExperimentID ');
    batch=extractAfter(notes(startsWith(notes,'Baseline batch ')),'Baseline batch ');
    assert(isscalar(tag) && isscalar(batch) && ~isempty(regexp(char(tag),'^[0-9a-fA-F]{64}$','once')) && ...
        ~isempty(regexp(char(batch),'^[0-9a-fA-F-]{36}$','once')),'Invalid baseline batch identification.');
    if ~isempty(R)
        expected=load(fullfile(cfg.work,'baseline_batch.mat'),'token','experimentID');
        assert(strcmp(tag,cfg.experimentID) && strcmp(tag,expected.experimentID) && strcmp(batch,expected.token), ...
            'Baseline workbooks belong to a different batch.');
    end
    out.parameters.source='Model execution';
    out.parameters.experimentID=char(tag);
    out.parameters.batch=char(batch);
end
out.parameters.methodIDs={registry.id};
out.parameters.displayNames={registry.display};
out.proposed.sampling='PlotData retains selected native extrema and grid samples. EventTimes retains every update.';
out.comparison.sampling='Group curves use the union of retained nodes. Table 2 uses full solver trajectories. The returned workbooks exclude full solver logs.';
base_validate(out,registry,R);
end

function base_validate(out,registry,R)
[books,~,fields]=base_catalog();
ids={registry.id};
data=cell(1,7);
for n=1:7
    data{n}=out.(fields{n+3}).(books{n+3}).PlotData;
end
assert(isequal(data{1}.Time_s,data{2}.Time_s,data{3}.Time_s));
assert(isequal(data{5}.Time_s,data{6}.Time_s));
assert(all(data{3}.UpperLimit==0.2 & data{3}.LowerLimit==-0.2) && all(abs(data{3}{:,2:13})<=.2+1e-10,'all'));
E=out.comparison.Follower_Updates.EventTimes;
allEvents=out.comparison.Figure_09_Cumulative_Updates.EventTimes;
assert(isequaln(E,allEvents),'The two complete event lists differ.');
proposed=out.proposed.Figure_06_Triggering_Times.EventTimes;
assert(isequaln(proposed,E(E.Method=="Proposed",:)));
assert(isequal(data{4}.EventTime_s,proposed.EventTime_s) && isequal(data{4}.Follower,proposed.Follower));
T=out.comparison.Table_02_Baseline_Performance.Summary;
D=out.comparison.Table_02_Baseline_Performance.FollowerDetails;
B=out.comparison.Follower_Updates.FollowerDetails;
S=out.comparison.Follower_Updates.TotalSummary;
assert(isequal(size(T),[6 8]) && isequal(size(D),[21 7]) && isequal(size(B),[21 7]) && isequal(size(S),[6 7]));
assert(isequal(T(2:end,1),ids(:)) && isequal(S(2:end,1),ids(:)));
assert(isequal(out.parameters.Comparison_Method_Parameters.Summary(2:end,1),ids(~strcmp(ids,'Proposed')).'));
assert(isequal(unique([0;E.EventTime_s;360]),data{7}.Time_s),'The cumulative time grid is incomplete.');
assert(all(ismember(E.Method,string(ids))) && all(ismember(E.Follower,1:4)));
for k=1:numel(ids)
    id=ids{k};
    row=find(strcmp(T(:,1),id));
    ib=find(strcmp(B(:,1),id)); ix=find(strcmp(D(:,1),id));
    assert(isscalar(row) && numel(ix)==4 && numel(ib)==4);
    assert(isequal(B(ib,2),{'F1';'F2';'F3';'F4'}) && isequal(B(ib,2),D(ix,2)));
    v=cell2mat(D(ix,3:6)); x=[mean(v(:,1)) mean(v(:,2)) mean(v(:,4)) sum(v(:,3))];
    assert(all(abs(x-cell2mat(T(row,[2 3 7 8])))<1e-10));
    counts=cell2mat(B(ib,3:4));
    assert(sum(counts(:,1))==T{row,5} && S{row,2}==T{row,5} && sum(counts(:,2))==S{row,6});
    assert(abs(T{row,6}-T{row,5}/1440)<1e-12);
    et=E(E.Method==string(id),:);
    for i=1:4
        sel=et.Follower==i;
        e=et.EventTime_s(sel);
        assert(all(diff(e)>0) && all(e>0 & e<=360) && isequal([numel(e) sum(e>330)],counts(i,:)));
        assert(all(abs(diff([0;e])-et.Interval_s(sel))<1e-10) && isequal(et.IsTail30(sel),e>330));
        if ~isempty(R)
            original=R.(id).events{i};
            assert(numel(e)==numel(original) && all(abs(e-original)<1e-12));
        end
    end
    stairsCount=cumsum(histcounts(et.EventTime_s,[-Inf;data{7}.Time_s(2:end);Inf]).');
    assert(isequal(stairsCount,data{7}.(id)) && stairsCount(end)==T{row,5},'Cumulative count mismatch for %s.',id);
    if ~isempty(R)
        r=R.(id);
        base_compare_metrics(T(row,:),r);
        for g=1:2
            y=base_align(r.groupT,r.group(:,g),data{4+g}.Time_s);
            assert(all(abs(data{4+g}.(id)-y)<1e-11),'Comparison plot mismatch for %s.',id);
        end
    end
end
if ~isempty(R)
    r=R.Proposed;
    signals={'epsilon_sigma','epsilon_omega','u_sat'};
    for j=1:3
        assert(all(abs(data{j}.Time_s-r.plotT)<1e-12));
        assert(all(abs(data{j}{:,2:13}-r.(signals{j}))<1e-12,'all'));
    end
end
fprintf('Verified 12 baseline workbooks and %d updates.\n',height(E));
end

function base_compare_metrics(row,r)
assert(strcmp(row{1},r.id));
assert(all(abs(cell2mat(row([2 3 5:8]))-r.metrics([1 2 4:7]))<1e-9),'Metric mismatch for %s.',r.id);
if isnan(r.metrics(3))
    assert(startsWith(string(row{4}),'N/A'));
else
    assert(abs(row{4}-r.metrics(3))<1e-9);
end
end

function base_draw(cfg,registry,out)
% Both formal export and replay draw the validated cells of each workbook.
[books,sections,fields]=base_catalog();
ids={registry.id};
colors=zeros(numel(ids),3); styles=cell(size(ids));
for k=1:numel(ids)
    switch ids{k}
        case 'Proposed', colors(k,:)=[0 .447 .698]; styles{k}='-';
        case 'DEFTC', colors(k,:)=[.835 .369 0]; styles{k}='--';
        case 'AETC', colors(k,:)=[.35 .35 .35]; styles{k}='-';
        case 'TTC_2p8Hz', colors(k,:)=[0 .62 .451]; styles{k}='-.';
        case 'TTC_0p5Hz', colors(k,:)=[.8 .475 .655]; styles{k}=':';
    end
end
palette=[0 .447 .698;.835 .369 0;0 .55 .38;.62 .28 .55];
lines={'-','--','-.',':'};
followers={'F1','F2','F3','F4'};
for n=3:9
    j=n+1;
    T=out.(fields{j}).(books{j}).PlotData;
    heights=[14.5 14.5 18 10 11 11 9];
    f=figure('Visible','off','Units','centimeters','Position',[2 2 18 heights(n-2)], ...
        'Color','w','Renderer','painters','DefaultAxesFontName','Times New Roman', ...
        'DefaultAxesFontSize',9,'DefaultLineLineWidth',1.05,'DefaultTextFontName','Times New Roman');
    closePlot=onCleanup(@()close(f));
    if n<=5
        torque=(n==5);
        rows=3+torque;
        layout=tiledlayout(f,rows,3,'TileSpacing','compact','Padding','compact');
        if torque, labels={'x','y','z'}; else, labels=followers; end
        t=T.Time_s;
        for row=1:rows
            if torque
                columns=1+3*(row-1)+(1:3);
                yLabel=sprintf('F%d, u_{sat} (N·m)',row);
            else
                columns=1+row+(0:3:9);
                if n==3
                    yLabel=sprintf('\\epsilon_{\\sigma i,%c}','x'+row-1);
                else
                    yLabel=sprintf('\\epsilon_{\\omega i,%c} (rad/s)','x'+row-1);
                end
            end
            for panel=1:2
                if panel==1
                    ax=nexttile(layout,[1 2]); use=true(size(t));
                else
                    ax=nexttile(layout); use=t>=330;
                end
                hold(ax,'on');
                for k=1:numel(columns)
                    plot(ax,t(use),T{use,columns(k)},'Color',palette(k,:),'LineStyle',lines{k});
                end
                if row==1 && panel==1, base_legend(ax,labels); end
                if torque && panel==1
                    plot(ax,t,T.UpperLimit,'k--','LineWidth',.65,'HandleVisibility','off');
                    plot(ax,t,T.LowerLimit,'k--','LineWidth',.65,'HandleVisibility','off');
                    ylim(ax,[-.22 .22]);
                end
                if panel==1, ylabel(ax,yLabel); end
                base_axes(ax,panel);
                if row==rows, xlabel(ax,'Time (s)'); end
                if row==1
                    if panel==1, title(ax,'(a)  Full interval','FontWeight','normal');
                    else, title(ax,'(b)  Final 30 s','FontWeight','normal'); end
                end
            end
        end
        names={'MRP attitude tracking error','Angular velocity tracking error','Saturated control torque'};
        ylabel(layout,names{n-2},'FontName','Times New Roman','FontSize',10);
    elseif n==6
        layout=tiledlayout(f,2,1,'TileSpacing','compact','Padding','compact');
        for panel=1:2
            ax=nexttile(layout); hold(ax,'on');
            for i=1:4
                e=T.EventTime_s(T.Follower==i);
                plot(ax,e,i*ones(size(e)),'|','Color',palette(i,:),'MarkerSize',7,'LineWidth',.8);
            end
            ylim(ax,[.5 4.5]); yticks(ax,1:4); yticklabels(ax,followers);
            base_axes(ax,panel);
            ylabel(ax,'Follower');
            xlabel(ax,sprintf('(%c)  Triggering time (s)','a'+panel-1));
        end
    elseif n==7 || n==8
        layout=tiledlayout(f,2,1,'TileSpacing','compact','Padding','compact');
        yLabel={'E_{\sigma}','E_{\omega} (rad/s)'};
        detailMax=[.015 .026];
        for panel=1:2
            ax=nexttile(layout); hold(ax,'on');
            use=T.Time_s>=330*(panel-1);
            for k=1:numel(ids)
                plot(ax,T.Time_s(use),T{use,ids{k}},'Color',colors(k,:),'LineStyle',styles{k});
            end
            if panel==1
                base_legend(ax,{registry.display});
            else
                % Only the magnified axis is limited. The full 0.5 Hz series
                % is retained in the line object and in the workbook.
                ylim(ax,[0 detailMax(n-6)]);
            end
            base_axes(ax,panel);
            ylabel(ax,yLabel{n-6});
            xlabel(ax,sprintf('(%c)  Time (s)','a'+panel-1));
        end
        names={'Group-average MRP attitude tracking error norm','Group-average angular velocity tracking error norm'};
        ylabel(layout,names{n-6},'FontName','Times New Roman','FontSize',9);
    else
        layout=tiledlayout(f,1,1,'TileSpacing','compact','Padding','compact');
        ax=nexttile(layout); hold(ax,'on');
        for k=1:numel(ids)
            stairs(ax,T.Time_s,T.(ids{k}),'Color',colors(k,:),'LineStyle',styles{k});
        end
        base_axes(ax,1);
        base_legend(ax,{registry.display});
        ylabel(ax,'Cumulative update count');
        xlabel(ax,'Time (s)');
    end
    file=fullfile(cfg.results,sections{j},[books{j} '.png']);
    exportgraphics(f,file,'Resolution',600,'BackgroundColor','white');
    clear closePlot
    info=imfinfo(file);
    assert(info.Width>2000 && info.Height>900,'Insufficient image resolution for Figure %d.',n);
end
end

function base_axes(ax,panel)
if panel==1, xlim(ax,[0 360]); xticks(ax,0:60:360);
else, xlim(ax,[330 360]); xticks(ax,330:10:360); end
box(ax,'on'); grid(ax,'on');
set(ax,'GridAlpha',.12,'TickDir','out','LineWidth',.6,'Layer','top');
end

function base_legend(ax,labels)
lg=legend(ax,labels,'NumColumns',numel(labels),'Box','off','Interpreter','none', ...
    'FontName','Times New Roman','FontSize',9,'AutoUpdate','off');
lg.Layout.Tile='north';
end

function base_markdown(cfg,out)
% Derive the narrative and measured values from the selected validated batch.
if isempty(cfg.markdown) || ~isfield(out.parameters,'methodIDs'),return,end
P=out.parameters;
controller=P.Table_01_Controller_and_Triggering_Parameters;
methods=P.Comparison_Method_Parameters;
notes=string(P.Common_Environment_and_Numerics.Notes(:,1));
T=out.comparison.Table_02_Baseline_Performance.Summary;
S=out.comparison.Follower_Updates.TotalSummary;
audit=controller.RuntimeAudit;
ids=P.methodIDs;
names=P.displayNames;
report={'# Baseline experiment for Sections 4.1 to 4.3'; ...
    ''; ...
    'Run Experiment_Main(''baseline'') for a fresh simulation. Use Experiment_Main(''resume'',''Batch'',folder) with the checkpoint folder of an interrupted run. Experiment_Main(''replot'') redraws the archived curves.'; ...
    ''; ...
    '## Conditions and metrics'; ...
    ''; ...
    'One moving leader L and four followers share the topology and physical parameters listed in Common_Environment_and_Numerics. Each actual inertia equals J + Delta_J. The variable-step ode45 integration covers 360 s with a maximum step of 0.001 s and relative and absolute tolerances of 1e-6 and 1e-8.'; ...
    ''; ...
    'Table 1 gives the controller and trigger parameters. Figures 3 to 6 show MRP and angular velocity tracking errors, saturated torque and triggering times. Figures 7 and 8 average the four Euclidean error norms. The comparison grid combines retained extrema and regular samples. Proposed and TTC interpolate from full trajectories, and DEFTC and AETC interpolate from their retained nodes. Figure 9 counts each follower update separately, excluding initialization.'; ...
    ''; ...
    'The two MAEs integrate the 12 absolute tracking errors over 330 to 360 s on native time axes. Convergence requires every follower to remain within 0.01 in MRP norm and 0.01 rad/s in angular velocity norm. The saturation fraction averages the time for which any axis exceeds its command limit across followers. The torque integral uses the saturated output on all axes.'; ...
    ''; ...
    '## Table 2 and update counts'; ...
    ''; ...
    '| Control method | MRP MAE | Angular velocity MAE (rad/s) | Convergence (s) | Updates, total / final 30 s | Any-axis saturation | Squared torque integral (N²·m²·s) |'; ...
    '|---|---:|---:|---:|---:|---:|---:|'};
for k=1:numel(ids)
    i=find(strcmp(T(:,1),ids{k})); j=find(strcmp(S(:,1),ids{k}));
    settle='N/A';
    if isnumeric(T{i,4}) && isfinite(T{i,4}),settle=sprintf('%.2f',T{i,4});end
    report{end+1,1}=sprintf('| %s | %.9f | %.9f | %s | %d / %d | %.4f%% | %.9f |', ...
        names{k},T{i,2},T{i,3},settle,T{i,5},S{j,6},100*T{i,7},T{i,8});
end
report{end+1,1}='';
p=find(strcmp(T(:,1),'Proposed'));
for id={'DEFTC','AETC'}
    i=find(strcmp(T(:,1),id{1}));
    report{end+1,1}=sprintf('Relative to %s, Proposed reduced updates by %.2f%% and MRP MAE by %.2f%%.', ...
        id{1},100*(1-T{p,5}/T{i,5}),100*(1-T{p,2}/T{i,2}));
end
report{end+1,1}='';
report{end+1,1}='## Design and runtime diagnostics';
report{end+1,1}='';
D=cell2mat(audit(2:end,9));
low=min(cell2mat(audit(2:end,14))); high=min(cell2mat(audit(2:end,15)));
passed=sum(cell2mat(audit(2:end,16)));
positive=all(cell2mat(controller.Lyapunov(2:end,8)));
report{end+1,1}=sprintf(['Proposed used D = %s. The offline Lyapunov positivity flag was %d. ' ...
    '%d of 4 followers passed the channel checks. Minimum lower and upper margins were %.10g and %.10g.'], ...
    mat2str(D.'),positive,passed,low,high);
valid=all(cell2mat(methods.Checks_DEFTC(2:end,2)));
match=all(cell2mat(methods.Checks_DEFTC_Paper(2:end,2)));
report{end+1,1}='';
report{end+1,1}=sprintf(['DEFTC follows the dynamic triggering design of Xie et al. (2024). The parameter validation flag was %d and the paper match flag was %d. ' ...
    'AETC follows the adaptive trigger and original design checks of Li et al. (2021). TTC evaluates Eq. (31) of Xie et al. (2024) with current neighbor information and holds the sampled torque.'],valid,match);
report{end+1,1}='';
for id={'TTC_2p8Hz','TTC_0p5Hz'}
    key=id{1};
    params=methods.(key);
    period=params{strcmp(params(:,1),'P.TTC.T_c_s'),2};
    checks=methods.(['Event_' key]);
    passed=all(cell2mat(checks(2:end,end)));
    if strcmp(P.source,'Reference archive')
        % The original external experiment note holds these two diagnostics.
        archived=struct('TTC_2p8Hz',-0.2861153238,'TTC_0p5Hz',-0.2870233825);
        margin=archived.(key);
    else
        prefix=[key ' minimum Gamma h minus delta '];
        margin=str2double(extractAfter(notes(startsWith(notes,prefix)),prefix));
    end
    assert(isscalar(margin) && isfinite(margin));
    report{end+1,1}=sprintf('- %s had a %.15g s period. Clock and hold checks gave %d. Minimum Gamma h minus delta was %.10g, with a lower-bound flag of %d.', ...
        names{strcmp(ids,key)},period,passed,margin,margin>=0);
end
report{end+1,1}='';
report{end+1,1}='## Reproducibility';
report{end+1,1}='';
report{end+1,1}=sprintf('%s identifier (SHA-256) %s.',P.source,P.experimentID);
if strcmp(P.source,'Reference archive')
    report{end+1,1}='The reference run used MATLAB 24.2.0.2712019 and Simulink 24.2 (R2024b). The two TTC margins come from its companion note.';
elseif isfield(cfg,'source') && strcmp(P.experimentID,cfg.experimentID)
    report{end+1,1}='';
    for k=1:height(cfg.source)
        report{end+1,1}=sprintf('- %s  %s',string(cfg.source.File(k)),string(cfg.source.CurrentFileSHA256(k)));
    end
end
if ~isfolder(cfg.markdown),mkdir(cfg.markdown);end
base_write_text(fullfile(cfg.markdown,'Baseline_Experiment.md'),[strjoin(report,newline) newline]);
end

function base_style_tables(outdir)
% Format only the baseline workbooks. Large data sheets keep their numeric XML intact.
files=[dir(fullfile(outdir,'4.1','*.xlsx')); dir(fullfile(outdir,'4.2','*.xlsx')); dir(fullfile(outdir,'4.3','*.xlsx'))];
assert(numel(files)==12,'Expected 12 baseline workbooks.');
for k=1:numel(files)
 target=fullfile(files(k).folder,files(k).name);tmp=tempname;mkdir(tmp);
 guard=onCleanup(@()base_clean_work(tmp));pkg=fullfile(tmp,'pkg');mkdir(pkg);unzip(target,pkg);
 core=fullfile(pkg,'docProps','core.xml');
 if isfile(core)
     props=xmlread(core);
     for name={'dc:creator','cp:lastModifiedBy','dc:description','cp:keywords'}
         nodes=props.getElementsByTagName(name{1});
         for j=0:nodes.getLength()-1, nodes.item(j).setTextContent(''); end
     end
     xmlwrite(core,props);
 end
 style=fullfile(pkg,'xl','styles.xml');doc=xmlread(style);
 fonts=doc.getElementsByTagName('fonts').item(0);fills=doc.getElementsByTagName('fills').item(0);
 xfs=doc.getElementsByTagName('cellXfs').item(0);
 fontid=str2double(char(fonts.getAttribute('count')));fillid=str2double(char(fills.getAttribute('count')));
 xf0=str2double(char(xfs.getAttribute('count')));
 font=doc.createElement('font');base_sub(font,'sz','val','11');base_sub(font,'name','val','Calibri');fonts.appendChild(font);
 headerfont=font.cloneNode(true);base_sub(headerfont,'b','','');base_sub(headerfont,'color','rgb','FF17365D');fonts.appendChild(headerfont);fonts.setAttribute('count',num2str(fontid+2));
 fill=doc.createElement('fill');pattern=doc.createElement('patternFill');pattern.setAttribute('patternType','solid');base_sub(pattern,'fgColor','rgb','FFE7EFF7');base_sub(pattern,'bgColor','indexed','64');fill.appendChild(pattern);fills.appendChild(fill);fills.setAttribute('count',num2str(fillid+1));
 formats=doc.getElementsByTagName('numFmts');
 if isempty(formats.item(0))
    fmts=doc.createElement('numFmts');
    fonts.getParentNode().insertBefore(fmts,fonts);
 else
    fmts=formats.item(0);
 end
 fmtStart=164;
 used=fmts.getElementsByTagName('numFmt');
 for a=0:used.getLength()-1
    fmtStart=max(fmtStart,1+str2double(char(used.item(a).getAttribute('numFmtId'))));
 end
 fmtCodes={'0.000000','0.000'};
 for a=1:numel(fmtCodes)
    fmt=doc.createElement('numFmt');
    fmt.setAttribute('numFmtId',num2str(fmtStart+a-1));
    fmt.setAttribute('formatCode',fmtCodes{a});
    fmts.appendChild(fmt);
 end
 fmts.setAttribute('count',num2str(fmts.getElementsByTagName('numFmt').getLength()));
 for typ=0:7
  xf=doc.createElement('xf');xf.setAttribute('fontId',num2str(fontid));xf.setAttribute('fillId','0');xf.setAttribute('borderId','0');xf.setAttribute('xfId','0');xf.setAttribute('applyFont','1');
  formats=[0 0 0 1 10 fmtStart 2 fmtStart+1]; number=formats(typ+1);xf.setAttribute('numFmtId',num2str(number));xf.setAttribute('applyNumberFormat','1');
  align=doc.createElement('alignment');align.setAttribute('vertical','center');if typ==0,align.setAttribute('wrapText','1');end
  if typ==1,xf.setAttribute('fontId',num2str(fontid+1));xf.setAttribute('fillId',num2str(fillid));xf.setAttribute('applyFill','1');align.setAttribute('wrapText','1');end
  xf.appendChild(align);xf.setAttribute('applyAlignment','1');xfs.appendChild(xf);
 end
 xfs.setAttribute('count',num2str(xf0+8));xmlwrite(style,doc);
 shared={};sf=fullfile(pkg,'xl','sharedStrings.xml');if isfile(sf),sd=xmlread(sf);si=sd.getElementsByTagName('si');for t=0:si.getLength()-1,shared{t+1}=char(si.item(t).getTextContent());end,end
 sheets=dir(fullfile(pkg,'xl','worksheets','sheet*.xml'));
 for s=1:numel(sheets)
  fn=fullfile(sheets(s).folder,sheets(s).name);
  if sheets(s).bytes>1500000
      base_style_large(fn,xf0+1);continue
  end
  fn=fullfile(sheets(s).folder,sheets(s).name);d=xmlread(fn);root=d.getDocumentElement();
  views=d.getElementsByTagName('sheetViews');if views.getLength()>0,root.removeChild(views.item(0));end
  views=d.createElement('sheetViews');v=d.createElement('sheetView');v.setAttribute('workbookViewId','0');v.setAttribute('showGridLines','0');
  pane=d.createElement('pane');pane.setAttribute('ySplit','1');pane.setAttribute('topLeftCell','A2');pane.setAttribute('activePane','bottomLeft');pane.setAttribute('state','frozen');v.appendChild(pane);views.appendChild(v);
  data=d.getElementsByTagName('sheetData').item(0);colsOld=d.getElementsByTagName('cols');if colsOld.getLength()>0,root.removeChild(colsOld.item(0));end
  formatNode=d.getElementsByTagName('sheetFormatPr');if formatNode.getLength()>0,root.insertBefore(views,formatNode.item(0));else,root.insertBefore(views,data);end
  hc=data.getElementsByTagName('row').item(0).getElementsByTagName('c');headerCells=hc.getLength();widths=repmat(25,1,max(1,headerCells));
  cols=d.createElement('cols');
  for c=1:max(1,headerCells)
   if headerCells>0,key=base_cell_text(hc.item(c-1),shared);else,key='';end
   if contains(key,{'Message','Definition','Detail'}),widths(c)=85;elseif contains(key,{'Meaning','Reference','Parameter','Column','Path'}),widths(c)=55;elseif contains(key,'Hash'),widths(c)=45;end
   if contains(key,{'Source','Module','Meaning','Value','ControlParameters','TriggerParameters','Check','Unit'}),widths(c)=46;end
   if ismember(key,{'Row','Page','Column'}),widths(c)=12;end
   if headerCells==1,widths(c)=112;end
   col=d.createElement('col');col.setAttribute('min',num2str(c));col.setAttribute('max',num2str(c));col.setAttribute('width',num2str(widths(c)));col.setAttribute('customWidth','1');cols.appendChild(col);
  end
  root.insertBefore(cols,data);
  rows=d.getElementsByTagName('row');
  for r=0:rows.getLength()-1
   row=rows.item(r);first=strcmp(char(row.getAttribute('r')),'1');rh=22;row.setAttribute('customHeight','1');if first,rh=46;end
   cells=row.getElementsByTagName('c');for c=0:cells.getLength()-1
    cell=cells.item(c);sty=xf0;
    if first,sty=xf0+1;
    elseif ~ismember(char(cell.getAttribute('t')),{'s','inlineStr','str','b','e'})
     value=cell.getElementsByTagName('v');if value.getLength()>0
      x=str2double(char(value.item(0).getTextContent()));if isfinite(x)
       address=char(cell.getAttribute('r'));
       letters=regexp(address,'^[A-Z]+','match','once');
       ci=0;for letter=letters,ci=26*ci+double(letter)-64;end
       key='';if ci>0 && ci<=headerCells,key=base_cell_text(hc.item(ci-1),shared);end
       if strcmp(key,'SatAnyAxisRatio'),sty=xf0+4;
       elseif startsWith(key,'MAE_'),sty=xf0+5;
       elseif strcmp(key,'SettlingTime_s'),sty=xf0+6;
       elseif strcmp(key,'J_u2_N2m2s'),sty=xf0+7;
       elseif x==fix(x) && abs(x)<1e10,sty=xf0+3;
       else,sty=xf0+2;end
      end
     end
    end
    cell.setAttribute('s',num2str(sty));
    if sty==xf0
     text=base_cell_text(cell,shared);address=char(cell.getAttribute('r'));letters=regexp(address,'^[A-Z]+','match','once');ci=0;for letter=letters,ci=26*ci+double(letter)-64;end
     if ci>0&&ci<=numel(widths),lines=strsplit(text,newline);nlines=0;for line=lines,weighted=sum(1+(double(line{1})>255));nlines=nlines+max(1,ceil(weighted/max(1,widths(ci)-2)));end;rh=max(rh,min(409.5,nlines*16));end
    end
   end
   row.setAttribute('ht',num2str(rh));
  end
  xmlwrite(fn,d);
 end
 all=dir(fullfile(pkg,'**','*'));all=all(~[all.isdir]);relative=cellfun(@(p,n)erase(fullfile(p,n),[pkg filesep]),{all.folder},{all.name},'UniformOutput',false);
 packed=fullfile(tmp,'styled.zip');zip(packed,relative,pkg);copyfile(packed,target,'f');
 fprintf('STYLED %s (values untouched)\n',files(k).name);
 clear guard;
end

end
function text=base_cell_text(cell,shared)
type=char(cell.getAttribute('t'));value=cell.getElementsByTagName('v');text='';
if strcmp(type,'s')&&value.getLength()>0,j=str2double(char(value.item(0).getTextContent()))+1;if j>=1&&j<=numel(shared),text=shared{j};end
elseif ismember(type,{'inlineStr','str'}),t=cell.getElementsByTagName('t');for j=0:t.getLength()-1,text=[text char(t.item(j).getTextContent())];end
end
end
function child=base_sub(parent,tag,key,value)
child=parent.getOwnerDocument().createElement(tag);if ~isempty(key),child.setAttribute(key,value);end;parent.appendChild(child);
end

function base_style_large(fn,id)
s=fileread(fn);b=strfind(s,'</row>');assert(~isempty(b));
p=s(1:b(1)-1);tail=s(b(1):end);
p=regexprep(p,'<sheetViews.*?</sheetViews>|<cols.*?</cols>','');
v=['<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/></sheetView></sheetViews>'];
pos=regexp(p,'<sheetFormatPr|<sheetData','once');
assert(~isempty(pos)&&startsWith(p,'<?xml'));p=[p(1:pos-1) v p(pos:end)];
p=strrep(p,'<sheetData>','<cols><col min="1" max="32" width="23" customWidth="1"/></cols><sheetData>');
p=regexprep(p,'\s(s|ht|customHeight)="[^"]*"','');
p=strrep(p,'<row ','<row ht="34" customHeight="1" ');
p=strrep(p,'<c ',sprintf('<c s="%d" ',id));
base_write_text(fn,[p tail]);
end
function ok=base_check_pass(r)
if istable(r), if ismember('Passed',r.Properties.VariableNames), ok=all(r.Passed); else, ok=all(r.Positive); end
elseif isfield(r,'Passed'), ok=logical(r.Passed); else, ok=false; end
end

