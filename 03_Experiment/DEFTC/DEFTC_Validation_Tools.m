function varargout = DEFTC_Validation_Tools(action,varargin)
% DEFTC parameter, structure and simulation checks.
% Actions: parameters, semantics, event, tail_mean, structure, step, all, revision.
% Signals use F1-F4 in column order, with L_state as the time-varying leader.
% The model and both tool functions must be in the same folder as DEFTC_Main.

switch lower(string(action))
    case "parameters"
        varargout{1}=validate_parameters(varargin{:});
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
C=P.DEFTC;
for name={'r','k0'}
    key=name{1}; check_value(['DEFTC.' key],C.(key),[1 1],0,Inf,false);
end
for name={'alpha','delta','epsilon','beta1','beta2','gamma','chi0','k1','k2'}
    key=name{1}; upper=Inf; inclusive=false;
    if strcmp(key,'delta'), upper=1; inclusive=true; end
    if strcmp(key,'gamma'), upper=1; end
    check_value(['DEFTC.' key],C.(key),[1 4],0,upper,inclusive);
end
check_value('N',P.N,[1 1],0,Inf,false);
check_value('d',P.d,[1 4],0,Inf,false);
for name={'A','B'}, check_value(name{1},P.(name{1}),[4 4],-Inf,Inf,false); end
for name={'Sigma_0','Omega_0','Gamma','U_b0','U_ba','nu_b','phi_b', ...
    'D_0_dist','D_a_dist','nu_d','phi_d'}
    check_value(name{1},P.(name{1}),[3 4],-Inf,Inf,false);
end
for name={'leader_offset','leader_amp','leader_freq','leader_phase','sigma_d','omega_d'}
    check_value(name{1},P.(name{1}),[3 1],-Inf,Inf,false);
end
for name={'J','Delta_J','J_actual'}, check_value(name{1},P.(name{1}),[3 3 4],-Inf,Inf,false); end
check_value('comparison_hold0',P.comparison_hold0,[23 4],-Inf,Inf,false);
for name={'u_max','stop_time','mean_recorded_length','max_step','rel_tol','abs_tol'}
    check_value(name{1},P.(name{1}),[1 1],0,Inf,false);
end
if P.mean_recorded_length>P.stop_time
    error('DEFTC:InvalidParameter','P.mean_recorded_length=%g must lie in (0,%g]. The window exceeds the duration.',P.mean_recorded_length,P.stop_time);
end

rows={}; passed=[]; detail={}; paperRows={}; paperPassed=[]; paperDetail={};
add('N=4',P.N==4,sprintf('N=%d',P.N));
add('Fixed topology d=[2 2 2 1]',isequal(P.d,[2 2 2 1]),mat2str(P.d));
add('delta_i in (0,1]',all(C.delta>0 & C.delta<=1),mat2str(C.delta));
add('gamma_i in (0,1)',all(C.gamma>0 & C.gamma<1),mat2str(C.gamma));
add('Positive alpha, epsilon, beta, chi0 and k0',all([C.alpha C.epsilon C.beta1 C.beta2 C.chi0 C.k0]>0),'');
expectedK1=2*(C.gamma.*C.beta1+C.beta2)./P.d;
expectedK2=(C.k0+1)./(P.d.*C.delta);
add('Derived first gain',max(abs(C.k1-expectedK1))<1e-12,mat2str(C.k1,10));
add('Derived second gain',max(abs(C.k2-expectedK2))<1e-12,mat2str(C.k2,10));
add('Initial packet of length 23',isequal(size(P.comparison_hold0),[23 4]),mat2str(size(P.comparison_hold0)));
add('Gamma entries in (0,1]',all(P.Gamma(:)>0 & P.Gamma(:)<=1),'');
add('u_max>0',isscalar(P.u_max)&&isfinite(P.u_max)&&P.u_max>0,num2str(P.u_max));
jok=true;
add('J_actual=J+Delta_J',max(abs(P.J_actual-P.J-P.Delta_J),[],'all')<1e-12,'Actual inertia matches physical settings');
for i=1:4, jok=jok && norm(P.J_actual(:,:,i)-P.J_actual(:,:,i).','fro')<1e-12 && all(eig(P.J_actual(:,:,i))>0); end
add('Positive definite actual inertia for every follower',jok,'');
add('Reference A and B',isequal(P.A,[0 1 0 0;1 0 1 0;1 1 0 0;1 0 0 0]) && ...
    isequal(P.B,diag([1 0 0 0])),mat2str(P.A));
paperC=struct('r',0.6,'alpha',0.001*ones(1,4),'delta',0.3*ones(1,4), ...
    'epsilon',1e-4*ones(1,4),'beta1',5*ones(1,4),'beta2',10*ones(1,4), ...
    'gamma',0.5*ones(1,4),'k0',0.1,'chi0',0.3*ones(1,4));
for name=fieldnames(paperC).'
    key=name{1}; paper_add(['Reference DEFTC.' key],isequal(C.(key),paperC.(key)),mat2str(C.(key),15));
end
paperJ=cat(3,diag([5.1 4.8 5]),diag([4.9 4.9 5.1]),diag([5 5.2 5.1]),diag([4.8 5.1 4.9]));
paper_add('Reference J, Delta_J=0, J_actual=J',isequal(P.J,paperJ) && isequal(P.Delta_J,zeros(3,3,4)) && ...
    isequal(P.J_actual,paperJ),'Inertia perturbation applied once');
paper_add('Reference Gamma',isequal(P.Gamma,[0.8 0.6 0.5 0.7;0.7 0.8 0.8 0.6;0.8 0.7 0.6 0.7]),mat2str(P.Gamma));
paper_add('Reference u_max=0.2',P.u_max==0.2,num2str(P.u_max));
add('Positive finite duration',isscalar(P.stop_time) && isfinite(P.stop_time) && P.stop_time>0, ...
    sprintf('StopTime=%.15g s. The reference study used 60 s. Extended durations are supported.',P.stop_time));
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
paper_add('Reference initial MRP',isequal(P.Sigma_0,[0.15 0.08 -0.09 0.12;0.22 0.18 0.12 -0.13;-0.15 -0.13 0.18 0.15]),mat2str(P.Sigma_0));
paper_add('Reference initial angular velocity',isequal(P.Omega_0,[0.15 -0.14 0.16 -0.13;-0.08 0.11 0.12 -0.17;0.12 0.13 -0.07 0.12]),mat2str(P.Omega_0));
paper_add('Reference leader parameters',isequal(P.leader_offset,[3;5;-2]*1e-3) && ...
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
paper_add('Bias and disturbance match by axis',envError<1e-12,sprintf('Independent sinusoidal residual %.3g',envError));

[sd,wd]=reference_state_local(0,P);
add('Consistent initial reference',max(abs([P.sigma_d-sd;P.omega_d-wd]))<1e-12,'Recomputed from current trajectory parameters');
packetError=0;
for i=1:4
    neighbor=[P.Sigma_0;P.Omega_0]*(P.A(i,:).'/sum(P.A(i,:)));
    L_state=[sd;wd]*P.B(i,i);
    expected=event_packet_local(P.Sigma_0(:,i),P.Omega_0(:,i),neighbor,L_state,0,i,P);
    packetError=max(packetError,max(abs(expected-P.comparison_hold0(:,i))));
end
add('Initial packet matches current parameters',packetError<1e-12,sprintf('Peak residual=%g. Refresh the 23-state packet.',packetError));

T=table(string(rows(:)),logical(passed(:)),string(detail(:)), ...
    'VariableNames',{'Check','Passed','Detail'});
PaperTable=table(string(paperRows(:)),logical(paperPassed(:)),string(paperDetail(:)), ...
    'VariableNames',{'Check','Matched','Detail'});
report=struct('Passed',all(T.Passed),'ParameterValid',all(T.Passed),'Table',T, ...
    'PaperMatch',all(PaperTable.Matched),'PaperTable',PaperTable,'PaperTimeMatch',P.stop_time==60);
if ~report.Passed
    disp(T(~T.Passed,:));
    error('DEFTC:InvalidParameter','Invalid parameters or derived quantities. Failed values: %s',strjoin(T.Check(~T.Passed)+": "+T.Detail(~T.Passed),", "));
end
fprintf('DEFTC parameter and derived quantity checks passed. PaperMatch=%d, original 60 s duration match=%d.\n',report.PaperMatch,report.PaperTimeMatch);
if ~report.PaperMatch || ~report.PaperTimeMatch
    fprintf('Custom settings. Deviations from the original paper are for reference only.\n');
    disp(PaperTable(~PaperTable.Matched,:));
end

    function paper_add(name,ok,txt)
        paperRows{end+1,1}=name; paperPassed(end+1,1)=logical(ok); paperDetail{end+1,1}=txt;
    end
    function check_value(name,value,shape,lower,upper,inclusive)
        valid=isnumeric(value) && isreal(value) && isequal(size(value),shape) && all(isfinite(value(:)));
        range=sprintf('Real and finite, size %s, values >%g and <%g',mat2str(shape),lower,upper);
        if inclusive, range=sprintf('Real and finite, size %s, values >%g and <=%g',mat2str(shape),lower,upper); end
        if valid
            valid=all(value(:)>lower) && (all(value(:)<upper) || (inclusive && all(value(:)<=upper)));
        end
        if ~valid
            if isnumeric(value), current=mat2str(value,15); else, current=class(value); end
            error('DEFTC:InvalidParameter','P.%s=%s. Expected %s. Check dimensions, finiteness, real values and bounds.',name,current,range);
        end
    end

    function add(name,ok,txt)
        rows{end+1,1}=name; passed(end+1,1)=logical(ok); detail{end+1,1}=txt;
    end
end


function report = validate_semantics(P)
for i=1:4
x=P.Sigma_0(:,i); w=P.Omega_0(:,i);
L_state=[P.sigma_d;P.omega_d]*P.B(i,i);
n=[P.Sigma_0;P.Omega_0]*(P.A(i,:).'/sum(P.A(i,:)));
nnew=n+[0.1;0;0;0.01;0;0];

packet=event_packet_local(x,w,n,L_state,0,i,P);
[e_1i,e_2i,s_i]=error_local(x,w,n,L_state,i,P);
packetError=norm(packet(7:9)-s_i);
expectedE1=zeros(3,1); expectedE2=zeros(3,1);
for j=find(P.A(i,:)~=0)
    expectedE1=expectedE1+P.A(i,j)*(x-P.Sigma_0(:,j));
    expectedE2=expectedE2+P.A(i,j)*(w-P.Omega_0(:,j));
end
expectedE1=expectedE1+P.B(i,i)*(x-L_state(1:3));
expectedE2=expectedE2+P.B(i,i)*(w-L_state(4:6));
assert(max(abs([e_1i-expectedE1;e_2i-expectedE2]))<1e-13);
assert(max(abs(packet-P.comparison_hold0(:,i)))<1e-13);
newpacket=event_packet_local(x,w,nnew,L_state,1,i,P);
neighborCandidateChanges=norm(newpacket(7:9)-packet(7:9));
[~,~,frozenS]=error_local(x,w,packet(11:16),L_state,i,P);
frozenError=norm(frozenS-s_i);

C=P.DEFTC;
expectedU=-C.k1(i)*s_i-C.k2(i)*C.alpha(i)*(1+norm(w)+norm(w)^2)*sign(s_i);
controlError=norm(packet(17:19)-expectedU);
[chi_dot_i,f,s_tilde_i]=trigger_local(s_i,s_i,C.chi0(i),i,P);
triggerInitError=norm(s_tilde_i);
budget=C.delta(i)*sum(s_i.^2)+C.epsilon(i);
dchiError=abs(chi_dot_i-(-C.beta1(i)*C.chi0(i)+C.beta2(i)*budget));

assert(packetError<1e-13 && neighborCandidateChanges>1e-8 && frozenError<1e-13 && ...
    controlError<1e-13 && triggerInitError<1e-13 && f<0 && dchiError<1e-13);
end

[~,~,~,dwd]=reference_analytic_local(3,P);
[~,wa]=reference_state_local(3-1e-4,P);
[~,wb]=reference_state_local(3+1e-4,P);
referenceDerivativeError=norm(dwd-(wb-wa)/(2e-4));

passed=packetError<1e-13 && neighborCandidateChanges>1e-8 && frozenError<1e-13 && ...
    controlError<1e-13 && triggerInitError<1e-13 && f<0 && dchiError<1e-13 && referenceDerivativeError<1e-8;
report=struct('Passed',passed,'InitialPacketSError',packetError, ...
    'NewNeighborChangesCandidatePacket',neighborCandidateChanges,'FrozenSnapshotSError',frozenError, ...
    'ControlLawError',controlError,'InitialTriggerError',triggerInitError,'DChiError',dchiError, ...
    'ReferenceDerivativeError',referenceDerivativeError);
assert(report.Passed,'DEFTC independent equation or Remark 2 check failed.');
fprintf('DEFTC control, triggering and Remark 2 snapshot checks passed.\n');
end


function report = validate_event_implementation(out,P)
values=zeros(4,8);
for i=1:4
    prefix=sprintf('F%d_',i);
    [~,held]=DEFTC_experiment_Tools('get_signal',out,[prefix 'held']);
    [~,u_i]=DEFTC_experiment_Tools('get_signal',out,[prefix 'u']);
    [~,s_i]=DEFTC_experiment_Tools('get_signal',out,[prefix 's']);
    [~,s_tilde_i]=DEFTC_experiment_Tools('get_signal',out,[prefix 'tilde']);
    [~,chi_i]=DEFTC_experiment_Tools('get_signal',out,[prefix 'chi']);
    [~,fun]=DEFTC_experiment_Tools('get_signal',out,[prefix 'trigger_f']);
    [~,chi_dot_i]=DEFTC_experiment_Tools('get_signal',out,[prefix 'dchi']);
    [~,sigma_i]=DEFTC_experiment_Tools('get_signal',out,[prefix 'sigma']);
    [~,omega_i]=DEFTC_experiment_Tools('get_signal',out,[prefix 'omega']);

    own=diff(held(:,10))>0;
    offHold=sum(any(abs(diff(held))>1e-10,2) & ~own);
    offControl=sum(any(abs(diff(u_i))>1e-10,2) & ~own);
    controlError=max(abs(u_i-held(:,17:19)),[],'all');

    C=P.DEFTC;
    s_ki=s_i+s_tilde_i;
    budget=C.delta(i)*sum(s_ki.^2,2)+C.epsilon(i)-sum(s_tilde_i.^2,2);
    triggerError=max(abs(fun+budget+chi_i));
    triggerError=max(triggerError,max(abs(chi_dot_i+C.beta1(i)*chi_i-C.beta2(i)*budget)));

    resetError=0;
    changed=[1;find(own)+1];
    for k=changed.'
        tk=held(k,10);
        [sd,wd]=reference_state_local(tk,P);
        L_state=[sd;wd]*P.B(i,i);
        packet=event_packet_local(sigma_i(k,:).',omega_i(k,:).',held(k,11:16).',L_state,tk,i,P);
        resetError=max(resetError,max(abs(held(k,:).'-packet)));
    end
    zeroFlagErrors=sum(abs(held(:,23))>1e-12);
    minChi=min(chi_i);
    passed=offHold==0 && offControl==0 && controlError<1e-8 && resetError<1e-6 && ...
        triggerError<1e-8 && zeroFlagErrors==0 && minChi>=-1e-8;
    values(i,:)=[offHold offControl controlError resetError triggerError zeroFlagErrors minChi passed];
end
T=array2table(values,'VariableNames',{'OffEventHoldChanges','OffEventControlChanges', ...
    'ControlHoldError','ResetPacketError','TriggerFormulaError','ZeroFlagErrors','MinChi','Passed'}, ...
    'RowNames',cellstr(compose('F%d',1:4)));
report=struct('Passed',all(T.Passed>0.5),'Table',T);
assert(report.Passed,'DEFTC event implementation check failed.');
report.Topology=validate_topology_logs(out,P);
report.Passed=report.Passed && all(report.Topology.Passed);
assert(report.Passed,'DEFTC broadcast, snapshot or reference log check failed.');
fprintf('DEFTC hold, packet and trigger checks passed.\n');
end


function report = calculate_tail_mean_errors(out,P)

assert(isfield(P,'mean_recorded_length'), ...
    ['Missing mean_recorded_length. Set it in DEFTC_Main.m ', ...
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

    [tSigma,sigma_i]=DEFTC_experiment_Tools( ...
        'get_signal',out,[prefix 'sigma']);

    leaderSigma=DEFTC_experiment_Tools( ...
        'get_leader',out,tSigma);

    sigmaError=sigma_i-leaderSigma(:,1:3);

    meanSigmaAxis=tail_mean_abs_local( ...
        tSigma,sigmaError,P.mean_recorded_length);

    [tOmega,omega_i]=DEFTC_experiment_Tools( ...
        'get_signal',out,[prefix 'omega']);

    leaderOmega=DEFTC_experiment_Tools( ...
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
    [t,x]=DEFTC_experiment_Tools('get_signal',out,[prefix 'sigma']);
    [~,w]=DEFTC_experiment_Tools('get_signal',out,[prefix 'omega']);
    [~,latest]=DEFTC_experiment_Tools('get_signal',out,[prefix 'latest_neighbor']);
    [~,frozen]=DEFTC_experiment_Tools('get_signal',out,[prefix 'frozen_neighbor_state']);
    [~,held]=DEFTC_experiment_Tools('get_signal',out,[prefix 'held']);
    [~,e_1i]=DEFTC_experiment_Tools('get_signal',out,[prefix 'e_1']);
    [~,e_2i]=DEFTC_experiment_Tools('get_signal',out,[prefix 'e_2']);
    [~,u_b_i]=DEFTC_experiment_Tools('get_signal',out,[prefix 'u_b']);
    [~,dist]=DEFTC_experiment_Tools('get_signal',out,[prefix 'rho']);
    expected=zeros(size(latest));
    for j=find(P.A(i,:)~=0)
        [tj,broadcast]=DEFTC_experiment_Tools('get_signal',out,sprintf('F%d_broadcast',j));
        assert(isequal(t,tj),'Broadcast and receiver time stamps must align sample by sample.');
        expected=expected+P.A(i,j)*broadcast/sum(P.A(i,:));
    end
    averageError=max(abs(latest-expected),[],'all');
    L_state=DEFTC_experiment_Tools('get_leader',out,t);
    a=sum(P.A(i,:)); b=P.B(i,i);
    e1error=max(abs(e_1i-(a*(x-frozen(:,1:3))+b*(x-L_state(:,1:3)))),[],'all');
    e2error=max(abs(e_2i-(a*(w-frozen(:,4:6))+b*(w-L_state(:,4:6)))),[],'all');
    own=diff(held(:,10))>0;
    changed=[1;find(own)+1];
    neighborError=max(abs(held(changed,11:16)-latest(changed,:)),[],'all');
    asyncCount=sum(any(abs(diff(latest))>1e-12,2) & ~own);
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
T=array2table(rows,'VariableNames',{'LatestAverageError','FrozenE1Error','FrozenE2Error', ...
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
model='DEFTC';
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
    source_is([sc '/Atomic_Hold'],2,[sc '/Dynamic_Event_Trigger'],1);
    source_is([sc '/Current_Error'],3,[sc '/Read_Held_State'],3);
    source_is([sc '/Event_Update_Packet'],3,[sc '/Neighbor_Broadcast'],1);

    hp=get_param([sc '/Atomic_Hold'],'PortHandles');
    dp=get_param([sc '/Read_Held_State'],'PortHandles');
    line=get_param(dp.Inport(1),'Line');
    assert(line~=-1 && get_param(line,'SrcPortHandle')==hp.State, ...
        'F%d Read_Held_State must use the Atomic_Hold state port.',i);
    assert(strcmp(get_param([sc '/Atomic_Hold'],'ExternalReset'),'rising'), ...
        'F%d Atomic_Hold ExternalReset must be rising.',i);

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

assert(strcmp(get_param(model,'Solver'),'ode45'),'DEFTC requires ode45.');
assert(abs(str2double(get_param(model,'StopTime'))-P.stop_time)<1e-12,'StopTime differs from P.');
assert(abs(str2double(get_param(model,'MaxStep'))-P.max_step)<1e-15,'MaxStep differs from P.');

report=struct('Passed',true,'Model',model,'NoOriginalNN',true,'Remark2StatePort',true, ...
    'TopologyPassed',true,'Solver',get_param(model,'Solver'));
fprintf('DEFTC topology, Remark 2 snapshot, control hold and isolation checks passed.\n');
end


function comparison = verify_step_refinement(P,referenceOut,destination)
root=fileparts(mfilename('fullpath'));
if nargin<2 || isempty(referenceOut)
    [~,referenceOut,referenceFolder]=DEFTC_experiment_Tools('run',P, ...
        struct('Label',[P.profile '_step_reference'],'Plot',false,'SaveRaw',false,'Validate',false));
else
    referenceFolder='provided_output';
end
if nargin<3 || isempty(destination)
    resultsRoot=fullfile(root,'results'); if ~exist(resultsRoot,'dir'), mkdir(resultsRoot); end
    destination=make_unique_folder(resultsRoot,[P.profile '_step_refinement']);
end
if ~exist(destination,'dir'), mkdir(destination); end

Q=P; Q.max_step=P.max_step/2;
[Rfine,fine,fineFolder]=DEFTC_experiment_Tools('run',Q, ...
    struct('Label',[P.profile '_half_step'],'Plot',false,'SaveRaw',false,'Validate',false));

grid=(0:0.01:P.stop_time).';
values=zeros(4,4);
for i=1:4
    prefix=sprintf('F%d_',i);
    [ta,sa]=DEFTC_experiment_Tools('get_signal',referenceOut,[prefix 'sigma']);
    [tb,sb]=DEFTC_experiment_Tools('get_signal',fine,[prefix 'sigma']);
    [ta,ia]=unique(ta,'last'); sa=sa(ia,:);
    [tb,ib]=unique(tb,'last'); sb=sb(ib,:);
    dx=max(abs(interp1(ta,sa,grid)-interp1(tb,sb,grid)),[],'all');

    [ta,wa]=DEFTC_experiment_Tools('get_signal',referenceOut,[prefix 'omega']);
    [tb,wb]=DEFTC_experiment_Tools('get_signal',fine,[prefix 'omega']);
    [ta,ia]=unique(ta,'last'); wa=wa(ia,:);
    [tb,ib]=unique(tb,'last'); wb=wb(ib,:);
    dw=max(abs(interp1(ta,wa,grid)-interp1(tb,wb,grid)),[],'all');

    [~,held]=DEFTC_experiment_Tools('get_signal',referenceOut,[prefix 'held']);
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
[R,out,folder]=DEFTC_experiment_Tools('run',P, ...
    struct('Label',[P.profile '_revision'],'Plot',true,'SaveRaw',true,'Validate',true));
report.ResultFolder=folder;
report.Analysis=R;
report.StepRefinement=verify_step_refinement(P,out,fullfile(folder,'step_refinement'));
report.Passed=report.Parameters.Passed && report.Semantics.Passed && report.Structure.Passed && ...
    all(R.Checks.ImplementationPassed);
fprintf('DEFTC validation completed. Passed=%d.\n',report.Passed);
end


function [e_1i,e_2i,s_i] = error_local(sigma_i,omega_i,neighborSnapshot,L_state,idx,P)
i=idx; a=sum(P.A(i,:)); b=P.B(i,i);
e_1i=a*(sigma_i-neighborSnapshot(1:3))+b*(sigma_i-L_state(1:3));
e_2i=a*(omega_i-neighborSnapshot(4:6))+b*(omega_i-L_state(4:6));
s_i=e_2i+P.DEFTC.r*e_1i;
end


function packet = event_packet_local(sigma_i,omega_i,neighbor,L_state,t,idx,P)
i=idx; C=P.DEFTC; a=sum(P.A(i,:)); b=P.B(i,i);
e_1i=a*(sigma_i-neighbor(1:3))+b*(sigma_i-L_state(1:3));
e_2i=a*(omega_i-neighbor(4:6))+b*(omega_i-L_state(4:6));
s_ki=e_2i+C.r*e_1i; varphi_i=1+norm(omega_i)+norm(omega_i)^2;
u_i=-C.k1(i)*s_ki-C.k2(i)*C.alpha(i)*varphi_i*sign(s_ki);
packet=[sigma_i;omega_i;s_ki;t;neighbor;u_i;e_1i;0];
end


function [chi_dot_i,f,s_tilde_i] = trigger_local(s_i,s_ki,chi_i,idx,P)
C=P.DEFTC; i=idx; s_tilde_i=s_ki-s_i;
budget=C.delta(i)*(s_ki.'*s_ki)+C.epsilon(i)-(s_tilde_i.'*s_tilde_i);
chi_dot_i=-C.beta1(i)*chi_i+C.beta2(i)*budget;
f=-budget-chi_i;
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
