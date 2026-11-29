function [q,dq,poseError,velocityError]=rigidProject(arms,q,rod,twist,grasp)
%RIGIDPROJECT Enforce fixed object-to-end-effector transforms after a step.
% Each EC66 has six joints. This projection is valid away from singularity.
q=q(:);twist=twist(:);dq=zeros(12,1);
poseError=zeros(2,1);velocityError=zeros(2,1);
for i=1:2
    idx=(6*i-5):(6*i);
    expected=rod*grasp{i};
    qi=q(idx);
    for iteration=1:6
        [tip,J]=dualarm.armGeometry(arms{i},qi);
        delta=[expected(1:3,4)-tip(1:3,4);...
            dualarm.rotLog(expected(1:3,1:3)*tip(1:3,1:3).')];
        if norm(delta)<1e-10,break;end
        if rcond(J)<1e-7,error('Rigid grasp projection: singular arm Jacobian');end
        correction=J\delta;
        if norm(correction)>0.1,error('Rigid grasp projection exceeded trust region');end
        qi=qi+correction;
    end
    [tip,J]=dualarm.armGeometry(arms{i},qi);
    residual=[expected(1:3,4)-tip(1:3,4);...
        dualarm.rotLog(expected(1:3,1:3)*tip(1:3,1:3).')];
    poseError(i)=norm(residual);
    if poseError(i)>1e-7,error('Rigid grasp projection did not converge');end
    r=expected(1:3,4)-rod(1:3,4);
    G=[eye(3) -dualarm.skew(r);zeros(3) eye(3)];
    dq(idx)=J\(G*twist);
    velocityError(i)=norm(J*dq(idx)-G*twist);
    q(idx)=qi;
end
end
