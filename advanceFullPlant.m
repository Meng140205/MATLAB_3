function [next,rod,twist,checks]=advanceFullPlant(c,X,rod,twist,u)
% Independent arm/object KKT plant and original object-anchored projection.
model=dualarm.localModel(c.arms,X(c.iq),X(c.iv),rod,twist,c.grasp,c.payload);
a=model.F*u+model.g; dt=c.dt;
q=X(c.iq)+dt*X(c.iv)+0.5*dt^2*a(1:12);
dq=X(c.iv)+dt*a(1:12);
rod(1:3,4)=rod(1:3,4)+dt*twist(1:3)+0.5*dt^2*a(13:15);
angle=dt*twist(4:6)+0.5*dt^2*a(16:18); theta=norm(angle);
K=dualarm.skew(angle);
if theta<1e-8
    dR=eye(3)+K+0.5*K*K;
else
    dR=eye(3)+sin(theta)/theta*K+((1-cos(theta))/theta^2)*K*K;
end
rod(1:3,1:3)=dR*rod(1:3,1:3);
twist=twist+dt*a(13:18);
raw=X; raw(c.iq)=q; raw(c.iv)=dq;
checks.pre=dualarm.closureMetric(c,raw);
[qp,vp]=dualarm.rigidProject(c.arms,q,rod,twist,c.grasp);
next=X; next(c.iq)=qp; next(c.iv)=vp;
checks.post=dualarm.closureMetric(c,next);
checks.correction=[norm(qp-q,inf);norm(vp-dq,inf)];
checks.acceleration=a(1:12);
checks.internal=model.internalF*u+model.internalG;
end
