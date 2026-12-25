function varargout = AETC_Validation_Tools(action,varargin)
% AETC parameter, structure and simulation checks.
% Actions: parameters, event, dynamic, tail_mean, step, structure, revision, all.
% Signals use F1-F4 in column order, with L_state as the time-varying leader.
% The model and both tool functions must be in the same folder as AETC_Main.

if nargin < 1
    error('Specify a validation action.');
end

switch lower(string(action))
    case "parameters"
        varargout{1} = verify_parameters(varargin{:});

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


function report = verify_parameters(P)
assert(isequal(P.A,[0 1 0 0;1 0 1 0;1 1 0 0;1 0 0 0]) && isequal(P.B,diag([1 0 0 0])));
assert(isequal(size(P.AETC.K),[3 6]) && isequal(size(P.AETC.Pric),[6 6]));
assert(norm(P.AETC.Pric-P.AETC.Pric','fro')<1e-12);
assert(isequal(P.AETC.R,eye(3)) && min(eig(P.AETC.Q))>0 && min(eig(P.AETC.Pric))>0);
res=norm(P.AETC.A_lin'*P.AETC.Pric+P.AETC.Pric*P.AETC.A_lin-P.AETC.Pric*P.AETC.B_lin*(P.AETC.R\P.AETC.B_lin')*P.AETC.Pric+P.AETC.Q,'fro');
abscissa=max(real(eig(P.AETC.A_lin+P.AETC.B_lin*P.AETC.K)));
valid=res<1e-10 && abscissa<0;
for key={'a','b','alpha','mu','epsilon_w','vartheta0','theta0','chi0','lambda_vartheta','lambda_theta','lambda_chi'}
 validateattributes(P.AETC.(key{1}),{'numeric'},{'scalar','real','finite','positive'});
end
for key={'Psi','Phi','Gamma_trigger'}
 validateattributes(P.AETC.(key{1}),{'numeric'},{'scalar','real','finite','nonnegative'});
end
values=zeros(4,6);
for i=1:4
 z=[P.e10(:,i);P.e20(:,i)];q=z'*P.AETC.Pric*z;u_i=AETC_control_local(z,P.AETC.p0(i),P);
 initError=max(abs(z-P.AETC.z0(:,i)));qError=abs(q-P.AETC.qsample0(i));
 margin=P.AETC.p0(i)-sqrt(P.AETC.Phi)/P.AETC.a;
 values(i,:)=[res abscissa margin max(abs(u_i)) min(1,P.u_max/max(abs(u_i))) valid&&margin>0&&initError<1e-12&&qError<1e-12];
end
report=array2table(values,'VariableNames',{'RiccatiResidual','NominalClosedLoopAbscissa','InitialGainMargin','InitialPeakTorque','InitialMinH','Positive'},'RowNames',cellstr(compose('F%d',1:4)));
assert(all(report.Positive),'AETC parameter or initialization check failed. Positive covers design and implementation assumptions.');
end


function report = validate_event(out,P)
values=zeros(4,30);
for i=1:4
 prefix=sprintf('F%d_',i);
 [t,held]=get_signal_local(out,[prefix 'held']);
 [~,x]=get_signal_local(out,[prefix 'sigma']);[~,w]=get_signal_local(out,[prefix 'omega']);
 [~,latest]=get_signal_local(out,[prefix 'latest_neighbor']);[~,broadcast]=get_signal_local(out,[prefix 'broadcast']);
 [~,z]=get_signal_local(out,[prefix 'AETC_zeta']);[~,zs]=get_signal_local(out,[prefix 'AETC_zeta_sample_state']);
 [~,zk]=get_signal_local(out,[prefix 'AETC_zeta_sample']);[~,p]=get_signal_local(out,[prefix 'AETC_p']);
 [~,c]=get_signal_local(out,[prefix 'AETC_c']);[~,q]=get_signal_local(out,[prefix 'AETC_q']);
 [~,qk]=get_signal_local(out,[prefix 'AETC_qsample_state']);[~,f]=get_signal_local(out,[prefix 'AETC_f']);
 [~,qcontrol]=get_signal_local(out,[prefix 'AETC_qsample']);[~,dp]=get_signal_local(out,[prefix 'AETC_dp']);
 [~,g]=get_signal_local(out,[prefix 'AETC_g']);[~,r]=get_signal_local(out,[prefix 'AETC_r']);
 [~,pulse]=get_signal_local(out,[prefix 'event_pulse']);[~,u_i]=get_signal_local(out,[prefix 'u']);
 [~,u_sat_i]=get_signal_local(out,[prefix 'u_sat']);
 saturationError=max(abs(u_sat_i-min(max(u_i,-P.u_max),P.u_max)),[],'all');
 L_state=AETC_experiment_Tools('get_leader',out,t);a=sum(P.A(i,:));b=P.B(i,i);
 expected=[a*(x-latest(:,1:3))+b*(x-L_state(:,1:3)) a*(w-latest(:,4:6))+b*(w-L_state(:,4:6))];
 currentError=max(abs(z-expected),[],'all');sampleError=max(abs(zk-held(:,17:22)),[],'all');
 activeZ=zs;if ~P.event_enabled,activeZ=z;end
 qe=sum(z.*(z*P.AETC.Pric),2);qse=sum(activeZ.*(activeZ*P.AETC.Pric),2);
 kv=z*P.AETC.K';ks=activeZ*P.AETC.K';ke=ks-kv;n2=sum(kv.^2,2);cbar=P.AETC.a*p+P.AETC.b*qe;
 fe=(qe-qse).^2.*sum(ks.^2,2)-P.AETC.Psi*n2-P.AETC.vartheta0*exp(-P.AETC.lambda_vartheta*t);
 ge=cbar.^2.*sum(ke.^2,2)-P.AETC.Phi*n2-P.AETC.theta0*exp(-P.AETC.lambda_theta*t);
 re=cbar.*vecnorm(ke,2,2)-P.AETC.Gamma_trigger*n2-P.AETC.chi0*exp(-P.AETC.lambda_chi*t);
 formulaError=max(abs([f-fe g-ge r-re]),[],'all');qError=max(abs([q-qe qk-qse]),[],'all');
 controlZ=zk;if ~P.event_enabled,controlZ=z;end
 controlQ=sum(controlZ.*(controlZ*P.AETC.Pric),2);
 qError=max(qError,max(abs(qcontrol-controlQ)));
 gainError=max(abs(c-(P.AETC.a*p+P.AETC.b*controlQ)));
 adaptationError=max(abs(dp-P.AETC.alpha*sum(ks.^2,2)));
 gainResetJump=max([0;abs(diff(p)).*(diff(t)==0)]);
 continuousControlChanges=sum(any(abs(diff(u_i))>1e-12,2)&(diff(held(:,10))==0)&(diff(t)>0));
 expectedPulse=P.event_enabled*(max([f g r],[],2)>=0);logicError=sum(pulse~=expectedPulse);
 ctrlError=0;for k=1:numel(t)
  zz=zk(k,:)';if ~P.event_enabled,zz=z(k,:)';end
  ctrlError=max(ctrlError,max(abs(u_i(k,:)'-AETC_control_local(zz,p(k),P))));
 end
 count=0;resetError=0;timeError=0;holdViolation=0;missing=0;stray=0;offBroadcast=0;
 if P.event_enabled
  changed=find(diff(held(:,10))>0)+1;count=numel(changed);events=held(changed,10);
  holdViolation=sum(any(abs(diff(held(:,[1:9 11:22])))>1e-10,2)&~(diff(held(:,10))>0));
  for k=changed'
   target=[x(k,:) w(k,:) zeros(1,3) zeros(1,6) expected(k,:)];
   resetError=max(resetError,max(abs(held(k,[1:9 11:22])-target)));
   timeError=max(timeError,abs(held(k,10)-t(k)));missing=missing+~any(pulse(abs(t-t(k))<1e-9)>0);
  end
  for k=find(pulse>0)'
   if isempty(events)||min(abs(events-t(k)))>1e-9,stray=stray+1;end
  end
  for k=(find(any(abs(diff(broadcast))>1e-10,2))+1)'
   if isempty(events)||min(abs(events-t(k)))>1e-9,offBroadcast=offBroadcast+1;end
  end
 else
  currentError=max(currentError,max(abs(broadcast-[x w]),[],'all'));
  count=sum(diff(held(:,10))>0);holdViolation=sum(any(abs(diff(held))>1e-10,2));
 end
 fCount=0;gCount=0;rCount=0;unattributed=0;nearCount=0;cacheNear=0;duplicateSnapshot=0;boundaryOnly=0;
 if P.event_enabled
  fCount=sum(f(changed)>=0);gCount=sum(g(changed)>=0);rCount=sum(r(changed)>=0);
  unattributed=sum(max([f(changed) g(changed) r(changed)],[],2)<0);
  boundaryOnly=sum(max([f(changed) g(changed) r(changed)],[],2)==0);
  near=find(diff([0;events])<1e-8);nearCount=numel(near);
  for n=near'
   if n>1
    k=changed(n);previous=changed(n-1);
    cacheNear=cacheNear+(norm(latest(k,:)-latest(previous,:))>1e-10);
    duplicateSnapshot=duplicateSnapshot+(norm(held(k,17:22)-held(previous,17:22))<=1e-10);
   end
  end
 end
 monotone=min(diff(p))>=-1e-9;
 finite=all(isfinite([held x w latest broadcast z zs zk p c q qk qcontrol dp f g r pulse u_i u_sat_i]),'all');
 passed=holdViolation==0&&resetError<1e-6&&timeError<1e-9&&missing==0&&stray==0&&offBroadcast==0&&currentError<1e-8&&sampleError<1e-8&&formulaError<1e-9&&qError<1e-9&&logicError==0&&ctrlError<1e-8&&monotone&&gainError<1e-9&&adaptationError<1e-9&&gainResetJump<1e-9&&saturationError<1e-10&&unattributed==0&&finite;
 values(i,:)=[count resetError timeError holdViolation missing stray passed currentError sampleError formulaError qError logicError ctrlError offBroadcast min(diff(p)) max(c) gainError adaptationError gainResetJump continuousControlChanges saturationError fCount gCount rCount unattributed nearCount cacheNear duplicateSnapshot boundaryOnly finite];
end
report=array2table(values,'VariableNames',{'EventCount','MaxResetError','MaxEventTimeError','OffEventChanges','MissingPulse','StrayPulseSamples','Passed','CurrentResidualError','SampleResidualError','MaxTriggerFormulaError','QuadraticError','TriggerLogicMismatches','ControlFormulaError','OffEventBroadcastChanges','MinGainIncrement','MaxAdaptiveGain','ControlGainError','AdaptationLawError','GainResetJump','BetweenEventControlChanges','SaturationFormulaError','EventsFromF','EventsFromG','EventsFromR','UnattributedEvents','IntervalsBelow10ns','NearEventsWithNeighborCacheJump','NearEventsWithDuplicateAETCSnapshot','BoundaryOnlyEvents','AllActiveSignalsFinite'},'RowNames',cellstr(compose('F%d',1:4)));
end


function u_i=AETC_control_local(z,p,P)
v=P.AETC.K*z;q=z'*P.AETC.Pric*z;n=norm(v);wv=zeros(3,1);
if P.AETC.smooth_w,wv=v/max(n,P.AETC.epsilon_w);elseif n>0,wv=v/n;end
u_i=(P.AETC.a*p+P.AETC.b*q)*v+P.AETC.mu*wv;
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
    below = any(h(1:end-1,:)<P.h_required,2);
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

for i=1:N
 [~,p]=get_signal_local(out,sprintf('F%d_AETC_p',i));
 [~,c]=get_signal_local(out,sprintf('F%d_AETC_c',i));
 report.LiGainFinite(i)=all(isfinite([p c]),'all');
 report.LiPNondecreasing(i)=min(diff(p))>=-1e-9;
 report.LiPInitial(i)=p(1);report.LiPFinal(i)=p(end);report.LiCMax(i)=max(c);
 report.LiGrowthFactor(i)=p(end)/p(1);
 report.Passed(i)=report.Passed(i)&&report.LiGainFinite(i)&&report.LiPNondecreasing(i);
end
writetable(report,fullfile(destination, ...
    'dynamic_inputs_and_event_density.csv'),'WriteRowNames',true);
end


function report = calculate_tail_mean_errors(out,P)

if ~isfield(P,'mean_recorded_length')
    error(['Missing mean_recorded_length in P. Set it in ', ...
        'the solver settings in AETC_Main.m.']);
end

validateattributes(P.mean_recorded_length,{'numeric'}, ...
    {'scalar','real','finite','positive','<=',P.stop_time}, ...
    mfilename,'P.mean_recorded_length');

N = size(P.A,1);
values = zeros(N,8);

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

    L_state = AETC_experiment_Tools('get_leader',out,t);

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
    values(i,3:5) = mean_sigma_axis;
    values(i,6:8) = mean_omega_axis;
end

report = array2table(values, ...
    'VariableNames',{'MeanAbsMRPError','MeanAbsOmegaError', ...
    'MeanAbsMRPAxis1','MeanAbsMRPAxis2','MeanAbsMRPAxis3', ...
    'MeanAbsOmegaAxis1','MeanAbsOmegaAxis2','MeanAbsOmegaAxis3'}, ...
    'RowNames',cellstr(compose('F%d',1:N)));
end


function comparison = verify_step(P)

root = fileparts(mfilename('fullpath'));
model = 'AETC';
load_system(fullfile(root,[model '.slx']));

mw = get_param(model,'ModelWorkspace');
originalP = getVariable(mw,'P');
restore = onCleanup(@() restore_solver_local(model,mw,originalP));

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

referenceIntegrity=validate_event(reference,P);
refinedIntegrity=validate_event(refined,Q);
comparison.ReferenceEventIntegrityPassed=referenceIntegrity.Passed;
comparison.RefinedEventIntegrityPassed=refinedIntegrity.Passed;
comparison.ReferenceIntervalsBelow10ns=referenceIntegrity.IntervalsBelow10ns;
comparison.RefinedIntervalsBelow10ns=refinedIntegrity.IntervalsBelow10ns;
comparison.Properties.UserData=struct( ...
    'ReferenceTailMean',calculate_tail_mean_errors(reference,P), ...
    'RefinedTailMean',calculate_tail_mean_errors(refined,Q));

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
model = 'AETC';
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
    source_is([trigger '/Trigger_Nonnegative'],1,[trigger '/AETC_Trigger_Calculation'],8);
    source_is([trigger '/Event'],1,[trigger '/Trigger_Nonnegative'],1);
    source_is([trigger '/AETC_Trigger_Calculation'],3,[trigger '/AETC_Adaptive_P'],1);
    source_is([trigger '/AETC_Adaptive_P'],1,[trigger '/AETC_Trigger_Calculation'],4);
    assert(strcmp(get_param([trigger '/AETC_Adaptive_P'],'ExternalReset'),'none'));
    assert(strcmp(get_param(holdBlock,'ShowStatePort'),'on'));
    assert(strcmp(get_param([sc '/Event_Sample_Hold/Zero_Derivative'],'Value'),'zeros(22,1)'));

    hp = get_param(holdBlock,'PortHandles');
    up = get_param([sc '/Event_Sample_Hold/Unpack_State'],'PortHandles');
    line = get_param(up.Inport(1),'Line');
    assert(line~=-1 && get_param(line,'SrcPortHandle')==hp.State, ...
        'Unpack_State in %s must use the Atomic_Hold state port.',sc);

    source_is([sc '/Event_Sample_Hold/Unpack_Output'],1,holdBlock,1);
    source_is([sc '/Controller'],1,[sc '/AETC_Current_Residual'],1);
    source_is([sc '/Controller'],2,[sc '/Event_Sample_Hold'],7);
    source_is([sc '/Controller'],3,[sc '/Dynamic_Event_Trigger'],2);
    controllerPorts=get_param([sc '/Controller'],'PortHandles');
    assert(numel(controllerPorts.Inport)==4 && numel(controllerPorts.Outport)==3);
    source_is([sc '/Controller'],4,[sc '/Index'],1);
    for name={'Chebyshev_NN','NN_Weight_Adaptation','Residual_Bound_Adaptation', ...
            'Legacy_NN_Terminator','Legacy_Residual_Terminator','Error_Calculation', ...
            'Attitude_Weight_r','Composite_Error','Neighbor_Snapshot','Snapshot_Mode', ...
            'Event_Attitude_Weight_r','Event_Composite_Error'}
        assert(getSimulinkBlockHandle([sc '/' name{1}])<0,'Unexpected block: %s',name{1});
    end
    for name={'Chi','Chi_And_Filter_Dynamics','Delta_Calculation','Delta_Derivative_Filter','Legacy_Zero3','sk'}
        assert(getSimulinkBlockHandle([trigger '/' name{1}])<0,'Unexpected threshold block: %s',name{1});
    end
    source_is([trigger '/Hit_Crossing'],1,[trigger '/AETC_Trigger_Calculation'],8);
    source_is([trigger '/Crossing_Monitor'],1,[trigger '/Hit_Crossing'],1);
    source_is([trigger '/AETC_Trigger_Calculation'],1,[trigger '/e1'],1);
    source_is([trigger '/AETC_Trigger_Calculation'],2,[trigger '/e2'],1);
    source_is([trigger '/AETC_Trigger_Calculation'],4,[trigger '/AETC_Time'],1);
    source_is([trigger '/AETC_Trigger_Calculation'],5,[trigger '/s'],1);
    source_is([sc '/Event_Sample_Hold/Atomic_Hold'],2,[sc '/Event_Sample_Hold/Event'],1);
    source_is([sc '/Event_Sample_Hold'],4,trigger,1);
    source_is([sc '/Event_Sample_Hold'],3,[sc '/Compatibility_Zero3'],1);
    source_is([sc '/Event_Sample_Hold'],5,[sc '/Compatibility_Zero6'],1);
    assert(strcmp(get_param([sc '/Compatibility_Zero3'],'Value'),'zeros(3,1)'));
    assert(strcmp(get_param([sc '/Compatibility_Zero6'],'Value'),'zeros(6,1)'));
    expectedInitial=sprintf('[P.Sigma_0(:,%d);P.Omega_0(:,%d);zeros(3,1);0;zeros(6,1);P.AETC.z0(:,%d)]',i,i,i);
    assert(strcmp(get_param([sc '/Event_Sample_Hold/Initial_Sample'],'Value'),expectedInitial));
    assert(strcmp(get_param([sc '/Event_Sample_Hold/AETC_Sample_Output_Selector'],'Indices'),'17:22'));
    for k=1:6
        names={'Sigma','Omega','s','Time','Latest_Neighbor','AETC_Residual'};
        source_is([sc '/Event_Sample_Hold/Pack'],k,[sc '/Event_Sample_Hold/' names{k}],1);
    end
    assert(strcmp(get_param([trigger '/AETC_Adaptive_P'],'InitialCondition'),sprintf('P.AETC.p0(%d)',i)));
    assert(strcmp(get_param([sc '/Input_Saturation'],'UpperLimit'),'P.u_max'));
    assert(strcmp(get_param([sc '/Input_Saturation'],'LowerLimit'),'-P.u_max'));
    assert(strcmp(get_param([sc '/Actuator_Effectiveness'],'Gain'),sprintf('P.Gamma(:,%d)',i)));
    source_is([sc '/Input_Saturation'],1,[sc '/Controller'],1);
    source_is([sc '/Actuator_Effectiveness'],1,[sc '/Input_Saturation'],1);
    source_is([sc '/Spacecraft_Dynamics'],1,[sc '/Actuator_Effectiveness'],1);
    rt=sfroot;chart=rt.find('-isa','Stateflow.EMChart','Path',[sc '/Controller']);
    assert(~any(contains(chart.Script,{'legacy_H','legacy_v','P.k1','P.Theta_gain','P.vhat0','P.epsilon_r'})));

    source_is([sc '/Dynamic_Event_Trigger'],1,[sc '/AETC_Current_Residual'],1);
    source_is([sc '/Dynamic_Event_Trigger'],2,[sc '/Event_Sample_Hold'],6);
    source_is([sc '/Dynamic_Event_Trigger'],3,[sc '/Index'],1);
    source_is([sc '/Event_Sample_Hold'],6,[sc '/AETC_Current_Residual'],1);
end

for i = 1:N
    average = sprintf('%s/F%d_Neighbor_Average',model,i);
    neighbors = find(P.A(i,:)~=0);
    ports = get_param(average,'PortHandles');
    assert(numel(ports.Inport)==numel(neighbors) && numel(ports.Outport)==1);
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
    if numel(neighbors)==1
        source_is([average '/Weighted_Sum'],2,[average '/Zero_Vector'],1);
        assert(strcmp(get_param([average '/Zero_Vector'],'Value'),'zeros(6,1)'));
    end
    source_is([average '/Neighbor_Average'],1,[average '/Weighted_Sum'],1);
    sc = sprintf('%s/F%d',model,i);
    source_is([sc '/Event_Error_Calculation'],1,[sc '/Spacecraft_Dynamics'],1);
    source_is([sc '/Event_Error_Calculation'],2,[sc '/Spacecraft_Dynamics'],2);
    source_is([sc '/Event_Error_Calculation'],3,[sc '/Neighbor_Broadcast'],1);
    source_is([sc '/Event_Error_Calculation'],4,[sc '/Leader'],1);
    source_is([sc '/Event_Error_Calculation'],5,[sc '/Index'],1);
    source_is([sc '/AETC_Current_Residual'],1,[sc '/Event_Error_Calculation'],1);
    source_is([sc '/AETC_Current_Residual'],2,[sc '/Event_Error_Calculation'],2);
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
root=fileparts(mfilename('fullpath'));model='AETC';
load_system(fullfile(root,[model '.slx']));
structure=verify_structure(P);offline=verify_parameters(P);
mw=get_param(model,'ModelWorkspace');originalP=getVariable(mw,'P');
restore=onCleanup(@() restore_solver_local(model,mw,originalP));
rows=NaN(2,6);modes=[1;0];counts=zeros(2,1);
for k=1:2
    Q=P;Q.event_enabled=modes(k);Q.stop_time=10;
    assignin(mw,'P',Q);apply_solver(model,Q);
    set_param(model,'SimulationCommand','update');out=sim(model);
    E=validate_event(out,Q);assert(all(E.Passed),'AETC short event check failed.');
    if ~Q.event_enabled,assert(all(E.EventCount==0),'An event occurred during continuous communication.');end
    rows(k,4:6)=[1 all(E.Passed) all(offline.Positive)];
    counts(k)=sum(E.EventCount);
end
orders=array2table(rows,'VariableNames',{'Order','BasisDimension','WeightDimension', ...
    'DimensionAndRunPassed','EventHoldPassed','OfflinePositive'});
orders.LiEventEnabled=modes;orders.LiEventCount=counts;
orders.LegacyNNApplicable=false(2,1);
destination=fullfile(root,'results','revision');if ~exist(destination,'dir'),mkdir(destination);end
writetable(orders,fullfile(destination,'order_checks.csv'));
result=struct('structure',structure,'offline',offline,'orders',orders, ...
    'passed',structure.Passed&&all(orders.DimensionAndRunPassed)&&all(orders.EventHoldPassed));
disp(orders);
end


function report = verify_all(out,P,destination)

if nargin < 3 || isempty(destination)
    destination = fullfile(fileparts(mfilename('fullpath')),'results','validation');
end

report = struct;
report.parameters = verify_parameters(P);
report.event = validate_event(out,P);
report.dynamic = validate_dynamic(out,P,destination);
report.structure = verify_structure(P);

report.passed = all(report.parameters.Positive) ...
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


function restore_solver_local(model,mw,P)
assignin(mw,'P',P);apply_solver(model,P);
end
