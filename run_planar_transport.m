function report=run_planar_transport(varargin)
%RUN_PLANAR_TRANSPORT Constant-height planar tracking by two torque-driven arms.
% referenceMode='world': exact formula in world coordinates, argument in seconds.
% referenceMode='anchored': translated feasible segment with a smooth phase.
root=fileparts(mfilename('fullpath'));
p=inputParser;
addParameter(p,'simDuration',62,@(x)validateattributesLogical(x));
addParameter(p,'referenceMode','anchored',@(s)any(strcmp(s,{'world','anchored'})));
addParameter(p,'controller','v3',@(s)any(strcmp(s,{'v3','v2'})));
addParameter(p,'makePlots',true,@(x)islogical(x)&&isscalar(x));
addParameter(p,'outputDir',fullfile(root,'results'),@(x)ischar(x)||isStringScalar(x));
addParameter(p,'verbose',true,@(x)islogical(x)&&isscalar(x));
parse(p,varargin{:}); opt=p.Results;
out=fullfile(opt.outputDir,['planar_' char(opt.referenceMode)],char(opt.controller));
if ~isfolder(out),mkdir(out);end
c.dt=.05; c.N=10;
steps=round(opt.simDuration/c.dt);
if steps<1 || abs(steps*c.dt-opt.simDuration)>1e-8
    error('V3:Duration','simDuration must be a positive multiple of 0.05 s.');
end
urdf=fullfile(root,'model_data','dualarm_effort.urdf');
c.arms={dualarm.loadArm(urdf,'left',[.01 .01]),dualarm.loadArm(urdf,'right',[.01 .01])};
c.payload=dualarm.rodInertia(fullfile(root,'model_data','rod_with_pose.sdf'));
q0=[1.1519855608624812;-2.1271652434076493;2.0510471815526485;...
    -1.4927644876148773;1.570789063937433;-0.41880370305441245;...
    1.1519852783099607;-2.127165249317388;2.0510485070664495;...
    -1.492764499929628;1.5707890042603168;-0.41880370006208273];
rod0=eye(4);
rod0(1:3,1:3)=dualarm.quatToRot([-0.0008759998879626704;...
    9.99999616311858e-7;8.759998879629624e-10;0.9999996163115246]);
rod0(1:3,4)=[2e-6;.299657;1.27105];
c.iq=[1:6,13:18]; c.iv=[7:12,19:24];
for i=1:2
    tip=dualarm.armGeometry(c.arms{i},q0((i-1)*6+(1:6)));
    c.grasp{i}=rod0\tip;
    c.tipToRod{i}=tip\rod0;
end
c.limits=[c.arms{1}.effort;c.arms{2}.effort];
c.lower=[c.arms{1}.lower;c.arms{2}.lower];
c.upper=[c.arms{1}.upper;c.arms{2}.upper];
c.Q=1./repelem([.003;pi/180;.01;.02],3).^2;
c.R=.01./c.limits.^2;
c.qpOptions=optimoptions('quadprog','Algorithm','interior-point-convex',...
    'Display','off','ConstraintTolerance',1e-8,'MaxIterations',500);
path=struct('mode',char(opt.referenceMode),'rod0',rod0,'duration',60,'phaseEnd',1);
if strcmp(path.mode,'anchored')
    [path.spline,path.splineDerivative]=dualarm.planarJointReference(c.arms,q0,path);
elseif strcmp(opt.controller,'v2')
    error('Planar:Baseline','V2 requires a reachable joint reference; select referenceMode anchored.');
else
    warning('Planar:Workspace',['Absolute path starts at y=1 m and vx=0.3 m/s. ',...
        'The original initial pose and actuator/speed limits are active.']);
end
X=zeros(24,1); X(c.iq)=q0; rod=rod0; twist=zeros(6,1);
[F,b,~,previous]=dualarm.jointDynamics(c,X);
full=dualarm.localModel(c.arms,q0,zeros(12,1),rod,twist,c.grasp,c.payload);
if max(abs([F*previous+b;full.F*previous+full.g]))>1e-7 || any(abs(previous)>c.limits)
    error('V3:Equilibrium','Initial equal-share torque is not a feasible equilibrium.');
end
Ubar=repmat(previous,1,c.N);
% Precompute reference samples, including the horizon beyond the final time.
refCount=steps+c.N+1;
referenceQ=nan(12,refCount); referenceDQ=referenceQ;
references=zeros(12,refCount); referenceT=zeros(4,4,refCount);
referenceTwist=zeros(6,refCount);
for n=1:refCount
    [Td,vd,phase]=dualarm.planarPose(path,(n-1)*c.dt);
    if isfield(path,'spline')
        referenceQ(:,n)=ppval(path.spline,phase);
        % dx/dphase is strictly positive on the selected segment.
        phaseRate=vd(1)/(0.1*cos(phase)+0.2);
        referenceDQ(:,n)=ppval(path.splineDerivative,phase)*phaseRate;
    end
    referenceT(:,:,n)=Td;
    referenceTwist(:,n)=vd;
    references(:,n)=dualarm.poseOutput(Td,vd,rod0(1:3,1:3));
end
stateHistory=zeros(24,steps+1); stateHistory(:,1)=X;
rodHistory=zeros(4,4,steps+1); rodHistory(:,:,1)=rod;
twistHistory=zeros(6,steps+1);
command.torque=zeros(steps,12); command.utilization=zeros(steps,2);
names={'torqueStep','cycleTime','solveTime','constraintViolation','accelerationMismatch'};
for i=1:numel(names),command.(names{i})=zeros(steps,1);end
command.predictionClosure=nan(steps,4); command.preClosure=zeros(steps,4);
command.postClosure=zeros(steps,4); command.projectionCorrection=zeros(steps,2);
command.internal=zeros(steps,12); command.oneStepError=nan(steps,2);
last=0; failedAt=NaN; stopReason='';
for k=1:steps
    try
        controllerClock=tic;
        window=k:k+c.N;
        if strcmp(opt.controller,'v3')
            solved=dualarm.solveJointMPC(c,X,Ubar,previous,references(:,window),rod(1:3,1:3));
            u=solved.U(:,1);
            Ubar=[solved.U(:,2:end),solved.U(:,end)];
            elapsed=solved.solveTime; violation=solved.violation;
        else
            model=dualarm.localModel(c.arms,X(c.iq),X(c.iv),rod,twist,c.grasp,c.payload);
            v2refs=zeros(c.N+1,36);
            for j=1:c.N+1
                n=window(j); Td=referenceT(:,:,n);
                rotDiff=dualarm.rotLog(Td(1:3,1:3)*rod(1:3,1:3)');
                v2refs(j,:)=[referenceQ(:,n)-X(c.iq);Td(1:3,4)-rod(1:3,4);...
                    rotDiff;referenceDQ(:,n);referenceTwist(:,n)]';
            end
            solved=dualarm.solveMPC(model,X(c.iq),v2refs,previous,c.lower,c.upper,c.limits,c.N,c.dt);
            u=solved.torque; elapsed=solved.solveTime; violation=solved.residual;
        end
        cycleTime=toc(controllerClock);
        % Diagnostics and plant integration are outside the controller timer.
        [F,b]=dualarm.jointDynamics(c,X);
        [next,nextRod,nextTwist,checks]=dualarm.advanceFullPlant(c,X,rod,twist,u);
        if any(~isfinite([next;nextRod(:);nextTwist;u]))
            error('V3:Plant','Nonfinite plant state or control.');
        end
        if strcmp(opt.controller,'v3')
            gaps=zeros(4,c.N+1);
            for j=1:c.N+1
                gaps(:,j)=dualarm.closureMetric(c,solved.nodes(:,j));
            end
            command.predictionClosure(k,:)=max(gaps,[],2)';
            [~,predictedRod]=dualarm.jointOutput(c,solved.nodes(:,2),rod(1:3,1:3));
            command.oneStepError(k,:)=[norm(predictedRod(1:3,4)-nextRod(1:3,4)),...
                norm(dualarm.rotLog(predictedRod(1:3,1:3)*nextRod(1:3,1:3)'))];
        end
        command.accelerationMismatch(k)=norm(F*u+b-checks.acceleration,inf);
        command.torque(k,:)=u'; use=abs(u)./c.limits;
        command.utilization(k,:)=[max(use(1:6)),max(use(7:12))];
        command.torqueStep(k)=max(abs(u-previous));
        command.cycleTime(k)=cycleTime; command.solveTime(k)=elapsed;
        command.constraintViolation(k)=violation;
        command.preClosure(k,:)=checks.pre'; command.postClosure(k,:)=checks.post';
        command.projectionCorrection(k,:)=checks.correction';
        command.internal(k,:)=checks.internal';
        X=next; rod=nextRod; twist=nextTwist; previous=u;
        stateHistory(:,k+1)=X; rodHistory(:,:,k+1)=rod; twistHistory(:,k+1)=twist;
        last=k;
        if opt.verbose && (k==1 || mod(k,100)==0 || k==steps)
            fprintf('Step %d/%d, t %.2f s, xyz error %.3f mm, controller %.3f s\n',...
                k,steps,k*c.dt,1000*norm(rod(1:3,4)-references(1:3,k+1)),cycleTime);
        end
    catch exception
        failedAt=(k-1)*c.dt;
        stopReason=getReport(exception,'basic','hyperlinks','off');
        warning('V3:Stopped','Stopped at %.3f s: %s',failedAt,stopReason);
        break
    end
end
valid=1:last+1; t=(valid'-1)*c.dt;
log=struct; log.time=t; log.X=stateHistory(:,valid)';
log.twist=twistHistory(:,valid)'; log.rod=rodHistory(:,:,valid);
log.xyz=reshape(rodHistory(1:3,4,valid),3,[])';
log.refXYZ=references(1:3,valid)'; log.xyzError=log.xyz-log.refXYZ;
log.attitudeDeg=zeros(last+1,1);
for n=valid
    log.attitudeDeg(n)=rad2deg(norm(dualarm.rotLog(rodHistory(1:3,1:3,n)*referenceT(1:3,1:3,n)')));
end
log.jointError=log.X(:,c.iq)-referenceQ(:,valid)';
fields=fieldnames(command);
for n=1:numel(fields)
    value=command.(fields{n}); log.(fields{n})=value(1:last,:);
end
report.controller=opt.controller; report.completed=(last==steps);
report.stopReason=stopReason; report.failedAt_s=failedAt; report.simulated_s=t(end);
report.referenceMode=path.mode;
report.finalXYZ_m=log.xyz(end,:); report.finalReferenceXYZ_m=log.refXYZ(end,:);
report.finalError_mm=1000*norm(log.xyzError(end,:));
report.peakHeightDrift_mm=1000*max(abs(log.xyz(:,3)-rod0(3,4)));
report.initialOffset_mm=1000*norm(log.xyzError(1,:));
errorsMM=1000*vecnorm(log.xyzError,2,2);
report.peakXYZ_mm=max(errorsMM); report.rmsXYZ_mm=sqrt(mean(errorsMM.^2));
report.peakAngle_deg=max(log.attitudeDeg); report.peakJoint_rad=max(abs(log.jointError),[],'all');
report.integratedEffort=c.dt*sum((log.torque.^2)*c.R);
report.peakTorqueRatio=max([0;log.utilization(:)]);
report.peakTorqueStep_Nm=max([0;log.torqueStep]);
report.peakQpViolation=max([0;log.constraintViolation]);
report.peakAccelerationMismatch=max([0;log.accelerationMismatch]);
report.accepted=report.completed && report.peakXYZ_mm<=3 && report.finalError_mm<=2 ...
    && report.peakAngle_deg<=1 && report.peakTorqueRatio<=1+1e-6 ...
    && report.peakTorqueStep_Nm<=.9+1e-6;
if strcmp(path.mode,'anchored')
    report.accepted=report.accepted && t(end)>=path.duration+2-1e-8 ...
        && report.peakJoint_rad<=.02 && max(abs(X(c.iv)))<=.01 && max(abs(twist))<=.005;
end
report.qpTiming=timingSummary(log.solveTime,c.dt);
report.controllerTiming=timingSummary(log.cycleTime,c.dt);
save(fullfile(out,'planar_tracking.mat'),'log','report','opt','q0','rod0','path','-v7');
tab=array2table([t,log.xyz,log.refXYZ,log.xyzError,log.attitudeDeg], ...
    'VariableNames',{'time_s','actual_x_m','actual_y_m','actual_z_m','ref_x_m', ...
    'ref_y_m','ref_z_m','ex_m','ey_m','ez_m','attitude_deg'});
writetable(tab,fullfile(out,'tracking.csv'));
if opt.makePlots && last>0, plot_transport3(log,out); end
if opt.verbose,disp(report);end
end

function ok=validateattributesLogical(x)
ok=isnumeric(x)&&isreal(x)&&isscalar(x)&&isfinite(x)&&x>0;
end

function stats=timingSummary(samples,dt)
if isempty(samples)
    values=nan(1,5);
else
    sorted=sort(samples);
    values=[samples(1),median(samples),sorted(ceil(.95*numel(samples))),...
        max(samples),mean(samples>dt)];
end
stats=struct('first_ms',1000*values(1),'median_ms',1000*values(2),...
    'p95_ms',1000*values(3),'max_ms',1000*values(4),'overPeriodFraction',values(5));
end
