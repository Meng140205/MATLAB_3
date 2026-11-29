function [pp,dpp]=planarJointReference(arms,q0,path)
% Continuation IK for the translated segment; used for evaluation and V2.
samples=61;
grid=linspace(0,path.phaseEnd,samples);
jointPath=zeros(12,numel(grid));
q=q0;
tips=cell(1,2);
for i=1:2
    sel=(6*i-5):(6*i);
    [tips{i},~]=dualarm.armGeometry(arms{i},q(sel));
end
maxPositionError=0;maxRotationError=0;minimumSigma=Inf;
options=optimoptions('lsqnonlin','Display','off',...
    'MaxFunctionEvaluations',80,'FunctionTolerance',1e-11,...
    'StepTolerance',1e-11,'OptimalityTolerance',1e-11);
for sample=1:numel(grid)
    for i=1:2
        sel=(6*i-5):(6*i);
        target=tips{i};
        phase=grid(sample);
        target(1:2,4)=target(1:2,4)+[0.1*sin(phase)+0.2*phase;cos(0.3*phase)-1];
        fun=@(qi) poseResidual(arms{i},qi,target);
        [answer,~,~,flag]=lsqnonlin(fun,q(sel),...
            arms{i}.lower+.01,arms{i}.upper-.01,options);
        residual=fun(answer);
        ep=norm(residual(1:3));
        er=norm(residual(4:6))/.2;
        if flag<=0 || ep>1e-5 || er>1e-4
            error('IK path failed at fraction %.3f, arm %d',grid(sample),i);
        end
        q(sel)=answer;
        [~,J]=dualarm.armGeometry(arms{i},answer);
        J(4:6,:)=.2*J(4:6,:);
        minimumSigma=min(minimumSigma,min(svd(J)));
        maxPositionError=max(maxPositionError,ep);
        maxRotationError=max(maxRotationError,er);
    end
    jointPath(:,sample)=q;
end
if minimumSigma<.005
    error('Planar:Singular','IK path approaches a singular configuration.');
end
pp=pchip(grid,jointPath);
[br,co,~,ord,dim]=unmkpp(pp);
dpp=mkpp(br,co(:,1:end-1).*(ord-1:-1:1),dim);
for t=linspace(0,path.duration,121)
    [~,vd,phase]=dualarm.planarPose(path,t);
    dq=ppval(dpp,phase)*(vd(1)/(0.1*cos(phase)+0.2));
    if max(abs(dq))>.2 || max(abs(vd(1:3)))>.05
        error('Planar:ReferenceSpeed','Reference exceeds the MPC speed bounds.');
    end
end
end

function residual=poseResidual(arm,q,target)
[actual,~]=dualarm.armGeometry(arm,q);
residual=[actual(1:3,4)-target(1:3,4);...
    .2*dualarm.rotLog(actual(1:3,1:3)*target(1:3,1:3).')];
end
