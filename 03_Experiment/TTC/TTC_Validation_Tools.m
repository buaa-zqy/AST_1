function varargout = TTC_Validation_Tools(action,varargin)
% TTC parameter, structure and simulation checks.
% Actions: parameters, zero_perturbation_inertia, semantics, event, tail_mean, structure, step, all, revision.
% Signals use F1-F4 in column order, with L_state as the time-varying leader.
% The model and both tool functions must be in the same folder as TTC_Main.

switch lower(string(action))
    case "parameters"
        varargout{1}=validate_parameters(varargin{:});
    case {"zero_perturbation_inertia","case1_inertia"}
        % Legacy zero-perturbation reference only. Use 'parameters' for the paper baseline.
        P=varargin{1};
        paperJ=cat(3,diag([5.1 4.8 5]),diag([4.9 4.9 5.1]),diag([5 5.2 5.1]),diag([4.8 5.1 4.9]));
        varargout{1}=isequal(P.J,paperJ) && isequal(P.Delta_J,zeros(3,3,4)) && isequal(P.J_actual,paperJ);
    case "semantics"
        varargout{1}=validate_semantics(varargin{:});
    case "event"
        varargout{1}=validate_event_implementation(varargin{:});
    case "tail_mean"
        varargout{1}=calculate_tail_mean_errors(varargin{:});
    case "structure"
        varargout{1}=verify_model_structure(varargin{:});
    case "step"
        varargout{1}=verify_step_refinement(varargin{:});
    case "all"
        varargout{1}=validate_all_existing_output(varargin{:});
    case "revision"
        varargout{1}=verify_revision(varargin{:});
    otherwise
        error('Unknown action: %s.',string(action));
end
end


function report = validate_parameters(P)
C=P.TTC;
rows={}; passed=[]; detail={};
add('Positive finite sampling frequency',isscalar(C.f_c_Hz)&&isreal(C.f_c_Hz)&&isfinite(C.f_c_Hz)&&C.f_c_Hz>0,num2str(C.f_c_Hz));
add('Period consistent with frequency',isscalar(C.T_c_s)&&isfinite(C.T_c_s)&&C.T_c_s>0&&abs(C.T_c_s*C.f_c_Hz-1)<1e-12,num2str(C.T_c_s));
add('N=4',P.N==4,sprintf('N=%d',P.N));
add('Fixed topology d=[2 2 2 1]',isequal(P.d,[2 2 2 1]),mat2str(P.d));
add('delta_i in (0,1]',all(C.delta>0 & C.delta<=1),mat2str(C.delta));
add('gamma_i in (0,1)',all(C.gamma>0 & C.gamma<1),mat2str(C.gamma));
add('Positive alpha, epsilon, beta, chi0 and k0',all([C.alpha_c C.epsilon C.beta1 C.beta2 C.chi0 C.k0]>0),'');
expectedK1=2*(C.gamma.*C.beta1+C.beta2)./P.d;
expectedK2=(C.k0+1)./(P.d.*C.delta);
add('Derived first gain',max(abs(C.k_1c-expectedK1))<1e-12,mat2str(C.k_1c,10));
add('Derived second gain',max(abs(C.k_2c-expectedK2))<1e-12,mat2str(C.k_2c,10));
add('Initial packet of length 23',isequal(size(P.comparison_hold0),[23 4]),mat2str(size(P.comparison_hold0)));
add('Gamma entries in (0,1]',all(P.Gamma(:)>0 & P.Gamma(:)<=1),'');
add('u_max>0',isscalar(P.u_max)&&isfinite(P.u_max)&&P.u_max>0,num2str(P.u_max));
add('Reference A and B',isequal(P.A,[0 1 0 0;1 0 1 0;1 1 0 0;1 0 0 0]) && ...
    isequal(P.B,diag([1 0 0 0])),mat2str(P.A));
paperC=struct('r_c',0.6,'alpha_c',0.001*ones(1,4),'delta',0.3*ones(1,4), ...
    'epsilon',1e-4*ones(1,4),'beta1',5*ones(1,4),'beta2',10*ones(1,4), ...
    'gamma',0.5*ones(1,4),'k0',0.1,'chi0',0.3*ones(1,4));
for name=fieldnames(paperC).'
    key=name{1}; add(['Reference TTC.' key],isequal(C.(key),paperC.(key)),mat2str(C.(key),15));
end
paperJ=cat(3,diag([5.1 4.8 5]),diag([4.9 4.9 5.1]),diag([5 5.2 5.1]),diag([4.8 5.1 4.9]));
paperDJ=cat(3,diag([0.10 -0.08 0.06]),diag([-0.08 0.08 0.06]), ...
    diag([0.08 0.08 -0.06]),diag([-0.07 0.08 0.05]));
paperActual=cat(3,diag([5.20 4.72 5.06]),diag([4.82 4.98 5.16]), ...
    diag([5.08 5.28 5.04]),diag([4.73 5.18 4.95]));
tol=1e-12;
fields={'J','Delta_J','J_actual'}; refs={paperJ,paperDJ,paperActual};
valid=false(1,3);
for k=1:3
    key=fields{k};
    valid(k)=isfield(P,key) && isnumeric(P.(key)) && isequal(size(P.(key)),[3 3 4]);
    add(['P.' key ' dimensions and type'],valid(k),'Expected a 3 by 3 by 4 numeric array');
end
for i=1:4
    sc=sprintf('F%d ',i);
    ready=valid;
    for k=find(valid)
        key=fields{k}; M=double(P.(key)(:,:,i));
        ready(k)=isreal(M) && all(isfinite(M),'all');
        add([sc key ' real and finite'],ready(k),'');
        if ~ready(k), continue; end
        err=max(abs(M-refs{k}(:,:,i)),[],'all');
        add([sc key ' nominal scenario'],err<=tol,sprintf('Peak absolute error %.3g',err));
        if k~=2
            add([sc key ' symmetric positive definite'],issymmetric(M) && all(eig(M)>0),'');
        end
    end
    if all(ready)
        err=max(abs(double(P.J_actual(:,:,i))-(double(P.J(:,:,i))+double(P.Delta_J(:,:,i)))),[],'all');
        add([sc 'J_actual=J+Delta_J'],err<=tol,sprintf('Peak absolute error %.3g',err));
    end
end
add('Reference Gamma',isequal(P.Gamma,[0.8 0.6 0.5 0.7;0.7 0.8 0.8 0.6;0.8 0.7 0.6 0.7]),mat2str(P.Gamma));
add('Reference u_max=0.2',P.u_max==0.2,num2str(P.u_max));
add('Positive finite duration',isscalar(P.stop_time) && isfinite(P.stop_time) && P.stop_time>0, ...
    sprintf('StopTime=%.15g s. The nominal duration is 360 s. Xie et al. used 60 s. Custom durations are supported.',P.stop_time));
meanLengthOK=isfield(P,'mean_recorded_length') && ...
    isscalar(P.mean_recorded_length) && ...
    isfinite(P.mean_recorded_length) && ...
    P.mean_recorded_length>0 && ...
    P.mean_recorded_length<=P.stop_time;

if isfield(P,'mean_recorded_length')
    meanLengthDetail=sprintf('mean_recorded_length=%.15g s', ...
        P.mean_recorded_length);
else
    meanLengthDetail='Missing P.mean_recorded_length';
end
add('Valid final averaging interval', ...
    meanLengthOK,meanLengthDetail);
add('Reference initial MRP',isequal(P.Sigma_0,[0.15 0.08 -0.09 0.12;0.22 0.18 0.12 -0.13;-0.15 -0.13 0.18 0.15]),mat2str(P.Sigma_0));
add('Reference initial angular velocity',isequal(P.Omega_0,[0.15 -0.14 0.16 -0.13;-0.08 0.11 0.12 -0.17;0.12 0.13 -0.07 0.12]),mat2str(P.Omega_0));
add('Reference leader parameters',isequal(P.leader_offset,[3;5;-2]*1e-3) && ...
    isequal(P.leader_amp,[2;3;1]*1e-3) && isequal(P.leader_freq,[0.1;0.2;0.1]) && ...
    isequal(P.leader_phase,[0;0;pi/2]),'Offsets, amplitudes, frequencies and phases match');
envError=0;
checkTimes=unique([0,min(3,P.stop_time),min(17,P.stop_time),P.stop_time]);
for t=checkTimes
    for i=1:4
        [ub,rho]=paper_environment_local(t,i);
        envError=max(envError,max(abs([ub-(P.U_b0(:,i)+P.U_ba(:,i).*sin(P.nu_b(:,i)*t+P.phi_b(:,i))); ...
            rho-(P.D_0_dist(:,i)+P.D_a_dist(:,i).*sin(P.nu_d(:,i)*t+P.phi_d(:,i)))])));
    end
end
add('Bias and disturbance match by axis',envError<1e-12,sprintf('Independent sinusoidal residual %.3g',envError));

T=table(string(rows(:)),logical(passed(:)),string(detail(:)), ...
    'VariableNames',{'Check','Passed','Detail'});
report=struct('Passed',all(T.Passed),'Table',T);
if ~report.Passed
    disp(T(~T.Passed,:));
    baseline=ismember(T.Check,["Reference Gamma","Reference u_max=0.2","Reference leader parameters","Bias and disturbance match by axis"]) | ...
        endsWith(T.Check," Delta_J nominal scenario") | endsWith(T.Check," J_actual nominal scenario");
    if all(T.Passed | baseline) && all(isfinite([P.leader_offset(:);P.leader_amp(:);P.leader_freq(:);P.leader_phase(:); ...
            P.U_b0(:);P.U_ba(:);P.D_0_dist(:);P.D_a_dist(:);P.comparison_hold0(:)]))
        error('TTC:ReferenceMismatch','TTC nominal scenario mismatch. %s',strjoin(T.Check(~T.Passed),', '));
    end
    error('TTC:InvalidParameters','Invalid TTC parameters or implementation. %s',strjoin(T.Check(~T.Passed),', '));
end
fprintf('TTC parameter and derived gain checks passed.\n');

    function add(name,ok,txt)
        rows{end+1,1}=name; passed(end+1,1)=logical(ok); detail{end+1,1}=txt;
    end
end


function report = validate_semantics(P)
errors=zeros(4,3);
for i=1:4
 x=P.Sigma_0(:,i); w=P.Omega_0(:,i); L_state=[P.sigma_d;P.omega_d]*P.B(i,i);
 n=[P.Sigma_0;P.Omega_0]*(P.A(i,:).'/sum(P.A(i,:)));
 [e_1i,e_2i,s_c]=error_local(x,w,n,L_state,i,P);
 a=zeros(3,1); b=zeros(3,1);
 for j=find(P.A(i,:)~=0)
  a=a+P.A(i,j)*(x-P.Sigma_0(:,j)); b=b+P.A(i,j)*(w-P.Omega_0(:,j));
 end
 a=a+P.B(i,i)*(x-L_state(1:3));b=b+P.B(i,i)*(w-L_state(4:6));
 C=P.TTC;u_i=-C.k_1c(i)*s_c-C.k_2c(i)*C.alpha_c(i)*(1+norm(w)+norm(w)^2)*sign(s_c);
 packet=event_packet_local(x,w,n,L_state,0,i,P);
 errors(i,:)=[max(abs([e_1i-a;e_2i-b;s_c-b-C.r_c*a])),max(abs(packet(17:19)-u_i)),max(abs(packet-P.comparison_hold0(:,i)))];
 [~,~,newS]=error_local(x,w,n+[.1;0;0;.01;0;0],L_state,i,P);
 assert(norm(newS-s_c)>1e-8);
end
report=struct('Passed',max(errors,[],'all')<1e-12&&abs(P.TTC.T_c_s*P.TTC.f_c_Hz-1)<1e-12,'Errors',errors);
assert(report.Passed,'Case 1 neighbor, Eq. (31) or initialization check failed.');
fprintf('Case 1 neighbor, Eq. (31) and initialization checks passed.\n');
end


function report = validate_event_implementation(out,P)
values=zeros(4,12);referenceTimes=[];Ts=P.TTC.T_c_s;tol=1e-8;
for i=1:4
 prefix=sprintf('F%d_',i);
 [t,held]=TTC_experiment_Tools('get_signal',out,[prefix 'held']);
 [~,u_i]=TTC_experiment_Tools('get_signal',out,[prefix 'u']);
 [~,sigma_i]=TTC_experiment_Tools('get_signal',out,[prefix 'sigma']);
 [~,omega_i]=TTC_experiment_Tools('get_signal',out,[prefix 'omega']);
 [~,latest]=TTC_experiment_Tools('get_signal',out,[prefix 'latest_neighbor']);
 own=diff(held(:,10))>tol;changed=[1;find(own)+1];times=held(changed,10);
 offHold=sum(any(abs(diff(held))>1e-10,2)&~own);
 offControl=sum(any(abs(diff(u_i))>1e-10,2)&~own);
 holdError=max(abs(u_i-held(:,17:19)),[],'all');
 alignment=max(abs(times-round(times/Ts)*Ts));
 expected=ceil(P.stop_time/Ts-1e-10);countError=abs(numel(times)-expected);
 interval=diff(times);if isempty(interval),minInterval=NaN;maxInterval=NaN;else,minInterval=min(interval);maxInterval=max(interval);end
 periodError=max([0;abs(interval-Ts)]);
 if i==1,referenceTimes=times;end
 if numel(times)==numel(referenceTimes),syncError=max(abs(times-referenceTimes));else,syncError=Inf;end
 L_state=TTC_experiment_Tools('get_leader',out,t);
 resetError=0;lawError=0;neighborError=0;
 for k=changed.'
  tk=held(k,10);
  packet=event_packet_local(sigma_i(k,:).',omega_i(k,:).',latest(k,:).',L_state(k,:).'*P.B(i,i),tk,i,P);
  resetError=max(resetError,max(abs(held(k,:).'-packet)));
  lawError=max(lawError,max(abs(held(k,17:19).'-packet(17:19))));
  neighborError=max(neighborError,max(abs(held(k,11:16)-latest(k,:))));
 end
 zeroFlagErrors=sum(abs(held(:,23))>1e-12);
 passed=offHold==0&&offControl==0&&holdError<tol&&resetError<1e-6&&lawError<1e-6&&neighborError<tol&&alignment<tol&&periodError<tol&&syncError<tol&&countError==0&&times(1)==0&&times(end)<P.stop_time-tol&&zeroFlagErrors==0;
 values(i,:)=[numel(times),minInterval,maxInterval,offHold,offControl,holdError,resetError,lawError,alignment,syncError,countError,passed];
end
T=array2table(values,'VariableNames',{'UpdatesIncludingInitial','MinUpdateInterval','MaxUpdateInterval','OffPeriodHoldChanges','OffPeriodControlChanges','ControlHoldError','ResetPacketError','TTCControlLawError','ClockAlignmentError','SynchronizationError','UpdateCountError','Passed'},'RowNames',cellstr(compose('F%d',1:4)));
report=struct('Passed',all(T.Passed>0.5),'Table',T);
report.Topology=validate_topology_logs(out,P);report.Passed=report.Passed&&all(report.Topology.Passed);
assert(report.Passed,'Case 1 periodic update, replay or control hold check failed.');
fprintf('Case 1 period, synchronization, Eq. (31) and hold checks passed.\n');
end


function report = calculate_tail_mean_errors(out,P)

assert(isfield(P,'mean_recorded_length'), ...
    ['Missing mean_recorded_length. Set it in TTC_Main.m ', ...
     'under solver settings.']);

validateattributes(P.mean_recorded_length,{'numeric'}, ...
    {'scalar','real','finite','positive'}, ...
    mfilename,'P.mean_recorded_length');

assert(P.mean_recorded_length<=P.stop_time, ...
    'mean_recorded_length cannot exceed P.stop_time.');

N=size(P.A,1);
values=zeros(N,2);

for i=1:N
    prefix=sprintf('F%d_',i);

    [tSigma,sigma_i]=TTC_experiment_Tools( ...
        'get_signal',out,[prefix 'sigma']);

    leaderSigma=TTC_experiment_Tools( ...
        'get_leader',out,tSigma);

    sigmaError=sigma_i-leaderSigma(:,1:3);

    meanSigmaAxis=tail_mean_abs_local( ...
        tSigma,sigmaError,P.mean_recorded_length);

    [tOmega,omega_i]=TTC_experiment_Tools( ...
        'get_signal',out,[prefix 'omega']);

    leaderOmega=TTC_experiment_Tools( ...
        'get_leader',out,tOmega);

    omegaError=omega_i-leaderOmega(:,4:6);

    meanOmegaAxis=tail_mean_abs_local( ...
        tOmega,omegaError,P.mean_recorded_length);

    values(i,1)=mean(meanSigmaAxis);
    values(i,2)=mean(meanOmegaAxis);
end

report=array2table(values, ...
    'VariableNames',{'MeanAbsMRP','MeanAbsOmega'}, ...
    'RowNames',cellstr(compose('F%d',1:N)));
end


function meanAxis = tail_mean_abs_local(t,errorSignal,windowLength)

t=t(:);

assert(size(errorSignal,1)==numel(t), ...
    'Time and error lengths differ.');

[t,idx]=unique(t,'last');
errorSignal=errorSignal(idx,:);

assert(numel(t)>=2 && t(end)>t(1), ...
    'Insufficient samples for the averaging window.');

tEnd=t(end);
tStart=max(t(1),tEnd-windowLength);

errorStart=interp1(t,errorSignal,tStart,'linear');

inside=t>tStart;

tTail=[tStart;t(inside)];
errorTail=[errorStart;errorSignal(inside,:)];

duration=tTail(end)-tTail(1);

if duration<=eps
    meanAxis=abs(errorTail(end,:));
else
    meanAxis=trapz(tTail,abs(errorTail),1)/duration;
end
end


function T=validate_topology_logs(out,P)
rows=zeros(4,9);
for i=1:4
    prefix=sprintf('F%d_',i);
    [t,x]=TTC_experiment_Tools('get_signal',out,[prefix 'sigma']);
    [~,w]=TTC_experiment_Tools('get_signal',out,[prefix 'omega']);
    [~,latest]=TTC_experiment_Tools('get_signal',out,[prefix 'latest_neighbor']);
    [~,held]=TTC_experiment_Tools('get_signal',out,[prefix 'held']);
    [~,e_1i]=TTC_experiment_Tools('get_signal',out,[prefix 'e_1']);
    [~,e_2i]=TTC_experiment_Tools('get_signal',out,[prefix 'e_2']);
    [~,u_b_i]=TTC_experiment_Tools('get_signal',out,[prefix 'u_b']);
    [~,dist]=TTC_experiment_Tools('get_signal',out,[prefix 'rho']);
    expected=zeros(size(latest));
    for j=find(P.A(i,:)~=0)
        [tj,broadcast]=TTC_experiment_Tools('get_signal',out,sprintf('F%d_broadcast',j));
        assert(isequal(t,tj),'Broadcast and receiver time stamps must align sample by sample.');
        expected=expected+P.A(i,j)*broadcast/sum(P.A(i,:));
    end
    averageError=max(abs(latest-expected),[],'all');
    L_state=TTC_experiment_Tools('get_leader',out,t);
    a=sum(P.A(i,:)); b=P.B(i,i);
    e1error=max(abs(e_1i-(a*(x-latest(:,1:3))+b*(x-L_state(:,1:3)))),[],'all');
    e2error=max(abs(e_2i-(a*(w-latest(:,4:6))+b*(w-L_state(:,4:6)))),[],'all');
    own=diff(held(:,10))>0;
    changed=[1;find(own)+1];
    neighborError=max(abs(held(changed,11:16)-latest(changed,:)),[],'all');
    asyncCount=NaN;
    initialError=max(abs([x(1,:).'-P.Sigma_0(:,i);w(1,:).'-P.Omega_0(:,i)]));
    paperSigma=1e-3*[3+2*sin(0.1*t),5+3*cos(0.2*t),-2+cos(0.1*t)];
    leaderError=max(abs(L_state(:,1:3)-paperSigma),[],'all');
    envError=0;
    for k=1:numel(t)
        [ub,rho]=paper_environment_local(t(k),i);
        [~,wd]=reference_state_local(t(k),P);
        leaderError=max(leaderError,max(abs(L_state(k,4:6).'-wd)));
        envError=max(envError,max(abs([u_b_i(k,:).'-ub;dist(k,:).'-rho])));
    end
    passed=max([averageError e1error e2error neighborError initialError leaderError envError])<1e-8;
    rows(i,:)=[averageError e1error e2error neighborError asyncCount initialError leaderError envError passed];
end
T=array2table(rows,'VariableNames',{'LatestAverageError','CurrentE1Error','CurrentE2Error', ...
    'EventNeighborError','AsyncNeighborUpdates','InitialStateError','LeaderReferenceError', ...
    'EnvironmentPaperError','Passed'},'RowNames',cellstr(compose('F%d',1:4)));
end


function [ub,rho]=paper_environment_local(t,i)
ubAll=1e-3*[0.2+0.3*cos(0.2*t),-0.3+0.1*sin(0.1*t),-0.2+0.2*sin(0.1*t),0.1+0.3*cos(0.2*t); ...
    -0.3+0.1*cos(0.1*t),-0.2+0.3*cos(0.2*t),-0.2+0.2*cos(0.3*t),-0.3+0.1*sin(0.2*t); ...
    0.1-0.2*sin(0.2*t),0.3-0.3*sin(0.1*t),0.2-0.1*cos(0.3*t),0.1-0.2*sin(0.2*t)];
rhoAll=1e-3*[2+sin(0.1*t),1+2*cos(0.2*t),3+3*cos(0.1*t),2+sin(0.2*t); ...
    1+2*cos(0.2*t),2+sin(0.1*t),2+cos(0.1*t),1+2*sin(0.2*t); ...
    2+sin(0.1*t),1+2*cos(0.2*t),2+sin(0.2*t),3+3*cos(0.1*t)];
ub=ubAll(:,i); rho=rhoAll(:,i);
end


function report = verify_model_structure(P)
root=fileparts(mfilename('fullpath'));
model='TTC';
modelFile=fullfile(root,[model '.slx']);
assert(isfile(modelFile),'Cannot find %s.',modelFile);
wasLoaded=bdIsLoaded(model);
if ~wasLoaded, load_system(modelFile); end
cleanup=onCleanup(@() close_if_needed(model,wasLoaded));
assert_model_path(model,modelFile);

assert(isequal(P.A,[0 1 0 0;1 0 1 0;1 1 0 0;1 0 0 0]));
assert(isequal(P.B,diag([1 0 0 0])));
requiredTop={'Leader_Reference','No_Leader_F2','No_Leader_F3','No_Leader_F4', ...
    'F1','F2','F3','F4','F1_Neighbor_Average','F2_Neighbor_Average', ...
    'F3_Neighbor_Average','F4_Neighbor_Average'};
for k=1:numel(requiredTop)
    assert(~isempty(find_system(model,'SearchDepth',1,'Name',requiredTop{k})), ...
        'Missing top-level block %s.',requiredTop{k});
end

for i=1:4
    sc=sprintf('%s/F%d',model,i);
    required={'Current_Error','Event_Update_Packet','Dynamic_Event_Trigger','Atomic_Hold', ...
        'Read_Held_State','Read_Held_Output','Neighbor_Broadcast','Spacecraft_Dynamics', ...
        'Environment_Inputs','Input_Saturation','Actuator_Effectiveness'};
    for k=1:numel(required)
        assert(~isempty(find_system(sc,'SearchDepth',1,'Name',required{k})), ...
            'F%d is missing block %s.',i,required{k});
    end
    forbidden={'Chebyshev_NN','NN_Weight_Adaptation','Residual_Bound_Adaptation', ...
        'Delta_Calculation','Delta_Derivative_Filter'};
    for k=1:numel(forbidden)
        assert(isempty(find_system(sc,'LookUnderMasks','all','Name',forbidden{k})), ...
            'F%d contains unexpected block %s.',i,forbidden{k});
    end

    source_is([sc '/Spacecraft_Dynamics'],1,[sc '/Actuator_Effectiveness'],1);
    source_is([sc '/Actuator_Effectiveness'],1,[sc '/Input_Saturation'],1);
    source_is([sc '/Input_Saturation'],1,[sc '/Read_Held_Output'],4);
    source_is([sc '/Spacecraft_Dynamics'],2,[sc '/Environment_Inputs'],1);
    source_is([sc '/Spacecraft_Dynamics'],3,[sc '/Environment_Inputs'],2);
    source_is([sc '/Read_Held_Output'],1,[sc '/Atomic_Hold'],1);
    source_is([sc '/Atomic_Hold'],1,[sc '/Event_Update_Packet'],1);
    source_is([sc '/Current_Error'],3,[sc '/Neighbor_Broadcast'],1);
    source_is([sc '/Event_Update_Packet'],3,[sc '/Neighbor_Broadcast'],1);

    source_is([sc '/Read_Held_State'],1,[sc '/Atomic_Hold'],1);
    source_is([sc '/Broadcast'],1,[sc '/Current_State'],1);
    assert(strcmp(get_param([sc '/Atomic_Hold/Periodic_ZOH'],'SampleTime'),'P.TTC.T_c_s'));
    rt=sfroot; chart=rt.find('-isa','Stateflow.EMChart','Path',[sc '/Event_Update_Packet']);
    assert(strcmp(chart.ChartUpdate,'DISCRETE')&&strcmp(chart.SampleTime,'P.TTC.T_c_s'));

    if P.B(i,i)>0
        source_is(sc,1,[model '/Leader_Reference'],1);
    else
        zero=sprintf('%s/No_Leader_F%d',model,i);
        source_is(sc,1,zero,1);
        assert(strcmp(get_param(zero,'Value'),'zeros(6,1)'));
    end
end

for i=1:4
    average=sprintf('%s/F%d_Neighbor_Average',model,i);
    neighbors=find(P.A(i,:)~=0);
    ports=get_param(average,'PortHandles');
    assert(numel(ports.Inport)==numel(neighbors) && numel(ports.Outport)==1);
    source_is(sprintf('%s/F%d',model,i),2,average,1);
    for k=1:numel(neighbors)
        j=neighbors(k);
        source_is(average,k,sprintf('%s/F%d',model,j),1);
        input=sprintf('%s/From_F%d',average,j);
        gain=sprintf('%s/Weight_F%d',average,j);
        assert(str2double(get_param(input,'Port'))==k);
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
end
assert(isempty(find_system(model,'SearchDepth',1,'Name','F1_F2_Communication')));
assert(isempty(find_system(model,'SearchDepth',1,'Name','F3_F4_Communication')));

assert(strcmp(get_param(model,'Solver'),'ode45'),'TTC requires ode45.');
assert(abs(str2double(get_param(model,'StopTime'))-P.stop_time)<1e-12,'StopTime differs from P.');
assert(abs(str2double(get_param(model,'MaxStep'))-P.max_step)<1e-15,'MaxStep differs from P.');

report=struct('Passed',true,'Model',model,'NoOriginalNN',true,'TTCPeriodicCurrentState',true, ...
    'TopologyPassed',true,'Solver',get_param(model,'Solver'));
fprintf('TTC topology, live neighbor, periodic sampling, hold and isolation checks passed.\n');
end


function comparison = verify_step_refinement(P,referenceOut,destination)
root=fileparts(mfilename('fullpath'));
if nargin<2 || isempty(referenceOut)
    [~,referenceOut,referenceFolder]=TTC_experiment_Tools('run',P, ...
        struct('Label',[P.profile '_step_reference'],'Plot',false,'SaveRaw',false,'Validate',true));
else
    referenceFolder='provided_output';
end
if nargin<3 || isempty(destination)
    resultsRoot=fullfile(root,'results'); if ~exist(resultsRoot,'dir'), mkdir(resultsRoot); end
    destination=make_unique_folder(resultsRoot,[P.profile '_step_refinement']);
end
if ~exist(destination,'dir'), mkdir(destination); end

Q=P; Q.max_step=P.max_step/2;
[Rfine,fine,fineFolder]=TTC_experiment_Tools('run',Q, ...
    struct('Label',[P.profile '_half_step'],'Plot',false,'SaveRaw',false,'Validate',true));

grid=(0:0.01:P.stop_time).';
values=zeros(4,4);
for i=1:4
    prefix=sprintf('F%d_',i);
    [ta,sa]=TTC_experiment_Tools('get_signal',referenceOut,[prefix 'sigma']);
    [tb,sb]=TTC_experiment_Tools('get_signal',fine,[prefix 'sigma']);
    [ta,ia]=unique(ta,'last'); sa=sa(ia,:);
    [tb,ib]=unique(tb,'last'); sb=sb(ib,:);
    dx=max(abs(interp1(ta,sa,grid)-interp1(tb,sb,grid)),[],'all');

    [ta,wa]=TTC_experiment_Tools('get_signal',referenceOut,[prefix 'omega']);
    [tb,wb]=TTC_experiment_Tools('get_signal',fine,[prefix 'omega']);
    [ta,ia]=unique(ta,'last'); wa=wa(ia,:);
    [tb,ib]=unique(tb,'last'); wb=wb(ib,:);
    dw=max(abs(interp1(ta,wa,grid)-interp1(tb,wb,grid)),[],'all');

    [~,held]=TTC_experiment_Tools('get_signal',referenceOut,[prefix 'held']);
    refEvents=numel(unique(held(held(:,10)>0,10)));
    values(i,:)=[dx dw refEvents Rfine.Metrics.Events(i)];
end
comparison=array2table(values,'VariableNames',{'MaxMRPComponentDifference','MaxOmegaComponentDifference', ...
    'ReferenceEvents','RefinedEvents'},'RowNames',cellstr(compose('F%d',1:4)));
writetable(comparison,fullfile(destination,'step_comparison.csv'),'WriteRowNames',true);
disp(comparison);
end


function report = validate_all_existing_output(out,P)
report=struct;
report.Parameters=validate_parameters(P);
report.Semantics=validate_semantics(P);
report.Event=validate_event_implementation(out,P);
report.Structure=verify_model_structure(P);
report.Passed=report.Parameters.Passed && report.Semantics.Passed && report.Event.Passed && report.Structure.Passed;
end


function report = verify_revision(P)
report=struct;
report.Parameters=validate_parameters(P);
report.Semantics=validate_semantics(P);
report.Structure=verify_model_structure(P);
[R,out,folder]=TTC_experiment_Tools('run',P, ...
    struct('Label',[P.profile '_revision'],'Plot',true,'SaveRaw',true,'Validate',true));
report.ResultFolder=folder;
report.Analysis=R;
report.StepRefinement=verify_step_refinement(P,out,fullfile(folder,'step_refinement'));
report.StepCountsPassed=all(report.StepRefinement.ReferenceEvents==report.StepRefinement.RefinedEvents);
report.StepFinite=all(isfinite(report.StepRefinement{:,1:2}),'all');
report.Passed=report.Parameters.Passed && report.Semantics.Passed && report.Structure.Passed && ...
    R.AllPass && report.StepCountsPassed && report.StepFinite;
fprintf('TTC validation completed. Passed=%d.\n',report.Passed);
end


function [e_1i,e_2i,s_c] = error_local(sigma_i,omega_i,neighborSnapshot,L_state,idx,P)
i=idx; a=sum(P.A(i,:)); b=P.B(i,i);
e_1i=a*(sigma_i-neighborSnapshot(1:3))+b*(sigma_i-L_state(1:3));
e_2i=a*(omega_i-neighborSnapshot(4:6))+b*(omega_i-L_state(4:6));
s_c=e_2i+P.TTC.r_c*e_1i;
end


function packet = event_packet_local(sigma_i,omega_i,neighbor,L_state,t,idx,P)
i=idx; C=P.TTC; a=sum(P.A(i,:)); b=P.B(i,i);
e_1i=a*(sigma_i-neighbor(1:3))+b*(sigma_i-L_state(1:3));
e_2i=a*(omega_i-neighbor(4:6))+b*(omega_i-L_state(4:6));
s_ck=e_2i+C.r_c*e_1i; varphi_i=1+norm(omega_i)+norm(omega_i)^2;
u_i=-C.k_1c(i)*s_ck-C.k_2c(i)*C.alpha_c(i)*varphi_i*sign(s_ck);
packet=[sigma_i;omega_i;s_ck;t;neighbor;u_i;e_1i;0];
end


function [dchi,f,tilde] = trigger_local(s_c,s_ck,chi,idx,P)
C=P.TTC; i=idx; tilde=s_ck-s_c;
budget=C.delta(i)*(s_ck.'*s_ck)+C.epsilon(i)-(tilde.'*tilde);
dchi=-C.beta1(i)*chi+C.beta2(i)*budget;
f=-budget-chi;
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


function S=skew_local(x)
S=[0 -x(3) x(2);x(3) 0 -x(1);-x(2) x(1) 0];
end


function source_is(destination,port,source,sourcePort)
dp=get_param(destination,'PortHandles'); sp=get_param(source,'PortHandles');
line=get_param(dp.Inport(port),'Line');
assert(line~=-1 && get_param(line,'SrcPortHandle')==sp.Outport(sourcePort), ...
    'Unexpected connection at %s, input port %d.',destination,port);
end


function close_if_needed(model,wasLoaded)
if ~wasLoaded && bdIsLoaded(model), close_system(model,0); end
end


function assert_model_path(model,modelFile)
loadedFile=get_param(model,'FileName');
assert(strcmpi(char(string(loadedFile)),char(string(modelFile))), ...
    'Close the copy of %s loaded from another folder.',model);
end


function folder = make_unique_folder(root,label)
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss'));
label=regexprep(char(label),'[^A-Za-z0-9_\-]+','_');
base=fullfile(root,[label '_' stamp]); folder=base; k=1;
while exist(folder,'dir'), folder=sprintf('%s_%02d',base,k); k=k+1; end
end
