function data = Experiment_Main(action,varargin)
%EXPERIMENT_MAIN Reproduce the spacecraft attitude consensus experiments.
% Tested on Windows 64-bit with MATLAB 24.2.0.2712019 and Simulink
% R2024b with Stateflow. AETC uses care from Control System Toolbox
% when available. Parallel Computing Toolbox is optional.
% Keep all four method folders alongside this file. Use a clean session.
%
% data = Experiment_Main();                % new baseline and 30 paired trials
% base = Experiment_Main('baseline');       % only Sections 4.1 through 4.3
% mc   = Experiment_Main('montecarlo');     % only Section 4.4
% data = Experiment_Main('load');           % existing spreadsheets, no simulation
% Experiment_Main('replot');                % redraw Figures 3 through 11
% Experiment_Main('export');                % re-export MC tables and all plots
% Experiment_Main('selftest');              % sources, seeds, 290 parameters, 11 factors
% Experiment_Main('interface');             % baseline and MC short log checks
% Experiment_Main('audit_deftc');           % DEFTC parameter and event audit
% Experiment_Main('rerun_aetc');            % replay AETC against existing baseline data
% Experiment_Main('pilot');                 % center and first three pairs outside results
% Experiment_Main('replay','MC000002');     % one condition, all five methods
% Experiment_Main('resume','Batch',folder); % resume an interrupted batch
% Experiment_Main('retry','Batch',folder);  % include failed runs in a resume
%
% data = Experiment_Main('load','MatFile',fullfile(tempdir,'study.mat'));
% save(fullfile(tempdir,'copy.mat'),'data','-v7.3')
% Experiment_Main('load','Markdown',fullfile(tempdir,'study_notes'));
% Experiment_Main('montecarlo','Workers',0);  % force serial execution
%
% The console prints a new checkpoint folder on each fresh run. Keep that
% folder for recovery. Supply it explicitly for resume or retry.
% A saved paper workbook is never a solver checkpoint. Other than replot,
% partial runs replace only the requested sections after all checks pass.
% Data fields parameters, proposed, comparison and monteCarlo follow 4.1-4.4.
% Missing sections in a single experiment are empty. Plot grids are sampled
% data. Full-rate solver logs are used for integration and released after
% each run. They are not reconstructed from the archived curves.
if nargin==0, action='all'; end
action=lower(char(action));
root=fileparts(mfilename('fullpath'));

%% Experiment settings

cfg.mode='formal';
cfg.N_pilot=3; cfg.N_runs=30;
cfg.seed=20261017; cfg.include_center_run=true;
cfg.resume=false; cfg.overwrite=false; cfg.retry_failed=false;
cfg.replay_id='';
cfg.short_interface_check=true;
cfg.distribution='uniform';
cfg.normal_sigma=1/3;
cfg.sampling_mode='group';
cfg.ranges.leader=struct('offset',.05,'amp',.10,'freq',.05,'phase_rad',.02);
cfg.ranges.disturbance=struct('dc',.10,'amp',.10);
cfg.ranges.umax=.05; cfg.ranges.Gamma=.05;
cfg.ranges.bias=struct('dc',.10,'amp',.10); cfg.ranges.dJ=.10;
cfg.enable_random=struct('leader',true,'disturbance',true,'umax',true, ...
    'Gamma',true,'bias',true,'dJ',true);
cfg.T=360; cfg.tail_seconds=30; cfg.max_step=1e-3;
cfg.rel_tol=1e-6; cfg.abs_tol=1e-8; cfg.saturation_tolerance=1e-10;
cfg.max_mae_sigma=[]; cfg.max_mae_omega=[];
cfg.settle_sigma=[]; cfg.settle_omega=[];
cfg.bootstrap_B=2000; cfg.bootstrap_seed=20261018;
cfg.plot=struct('dpi',600,'log_y',true,'paired_lines',false, ...
    'paired_ids',{{'MC000001','MC000002','MC000003'}},'show_center',false, ...
    'valid_only',true,'width_cm',18,'font_size',10);

cfg.center.DEFTC=struct; cfg.center.AETC=struct; cfg.center.TTC=struct;



% Common environment, solver settings and independent Proposed parameters
c.profile='dynamic_manual';
c.A=[0 1 0 0;1 0 1 0;1 1 0 0;1 0 0 0]; c.B=diag([1 0 0 0]);
c.p=2; c.xmax=[.30;.35;.30;.25;.25;.25]; c.nn_enabled=1;
c.r=1.3; c.k1=[3.6 3.6 3.6 3.6]; c.epsilon_r=.1;
c.Theta_gain=4; c.l_H=90; c.xi=.03; c.gamma_v=.5; c.vhat0=.03;
c.eps_H=.1; c.eps_v=1; c.eta=10;
c.beta1=.001; c.beta2=.7; c.beta3=.0001; c.kappa=.05;
c.delta_1=2.2e-4; c.c_delta=.3; c.mu_1=.02; c.k_delta=1;
c.epsilon_delta=.01; c.epsilon_t=1e-5; c.lambda_q=10; c.zeta_0=.2; c.event_enabled=1;
c.u_max=.2;
c.J=cat(3,diag([5.1 4.8 5.0]),diag([4.9 4.9 5.1]),diag([5.0 5.2 5.1]),diag([4.8 5.1 4.9]));
c.Delta_J=cat(3,diag([.10 -.08 .06]),diag([-.08 .08 .06]),diag([.08 .08 -.06]),diag([-.07 .08 .05]));
c.j_lower=4.6; c.j_upper=5.4;
c.Gamma=[.8 .6 .5 .7;.7 .8 .8 .6;.8 .7 .6 .7];
c.U_b0=1e-3*[.2 -.3 -.2 .1;-.3 -.2 -.2 -.3;.1 .3 .2 .1];
c.U_ba=1e-3*[.3 .1 .2 .3;.1 .3 .2 .1;.2 .3 .1 .2];
c.nu_b=[.2 .1 .1 .2;.1 .2 .3 .2;.2 .1 .3 .2];
c.phi_b=[pi/2 0 0 pi/2;pi/2 pi/2 pi/2 0;pi pi 3*pi/2 pi];
c.D_0_dist=1e-3*[2 1 3 2;1 2 2 1;2 1 2 3];
c.D_a_dist=1e-3*[1 2 3 1;2 1 1 2;1 2 1 3];
c.nu_d=[.1 .2 .1 .2;.2 .1 .1 .2;.1 .2 .2 .1];
c.phi_d=[0 pi/2 pi/2 0;pi/2 0 pi/2 0;0 pi/2 0 pi/2];
c.leader_offset=[3;5;-2]*1e-3; c.leader_amp=[2;3;1]*1e-3;
c.leader_freq=[.1;.2;.1]; c.leader_phase=[0;0;pi/2];
c.Sigma_0=[.15 .08 -.09 .12;.22 .18 .12 -.13;-.15 -.13 .18 .15];
c.Omega_0=[.15 -.14 .16 -.13;-.08 .11 .12 -.17;.12 .13 -.07 .12];
c.stop_time=cfg.T; c.max_step=cfg.max_step; c.rel_tol=cfg.rel_tol;
c.abs_tol=cfg.abs_tol; c.mean_recorded_length=cfg.tail_seconds;
commonNames={'A','B','J','Delta_J','Gamma','u_max','U_b0','U_ba','nu_b','phi_b', ...
 'D_0_dist','D_a_dist','nu_d','phi_d', ...
 'leader_offset','leader_amp','leader_freq','leader_phase','Sigma_0','Omega_0', ...
 'stop_time','max_step','rel_tol','abs_tol','mean_recorded_length'};
cfg.center.common=struct;
for k=1:numel(commonNames),key=commonNames{k};cfg.center.common.(key)=c.(key);end
cfg.center.proposed=rmfield(c,commonNames);

% Keep nominal effectiveness fixed. The model derives D from each actual Gamma.
p=cfg.center.proposed; p.Gamma0=cfg.center.common.Gamma;
p.h_des=.12; p.L_fraction=.30; p.c_channel=.30*ones(1,4);
p.theta_s=[.5 .5 .5 .2]; p.nu_H=.25*ones(1,4);
p.lambda0_proof=[.884 .872 .860 .386];
cfg.center.proposed=p;
cfg.channel_bounds_policy='declared_formula';
cfg.metric_version='MC44_D_snapshot_TTC';
cfg.local_workers=2; % Upper bound. Memory availability may force serial execution.
registry=Experiment_Tools('registry',root);
cfg.method_ids={registry.id};
cfg.display_names={registry.display};
cfg.root=root;
if strcmp(action,'replay')
    assert(~isempty(varargin),'Supply CENTER or MC000001 through MC000030.');
    cfg.replay_id=char(varargin{1}); varargin(1)=[];
end
opt=inputParser;
addParameter(opt,'MatFile','',@(x)ischar(x)||isStringScalar(x));
addParameter(opt,'Markdown','',@(x)ischar(x)||isStringScalar(x));
addParameter(opt,'Batch','',@(x)ischar(x)||isStringScalar(x));
addParameter(opt,'Workers',cfg.local_workers,@(x)isnumeric(x)&&isscalar(x)&&ismember(x,[0 1 2]));
parse(opt,varargin{:});
cfg.local_workers=opt.Results.Workers;
cfg.matfile=char(opt.Results.MatFile);
cfg.markdown=char(opt.Results.Markdown);
cfg.work=char(opt.Results.Batch);
data=Experiment_Tools(action,cfg);
end
