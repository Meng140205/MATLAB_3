function [next,A,B,out,C] = linearStage(c,X,u,Ranchor)
% Differentiate the projected input-state map and both cost/constraint outputs.
% Build derivatives of the projection as a separate factor (chain rule).
X=dualarm.projectJoints(c,X);
[F,b]=dualarm.jointDynamics(c,X);
a=F*u+b;
raw=X;
raw(c.iq)=X(c.iq)+c.dt*X(c.iv)+0.5*c.dt^2*a;
raw(c.iv)=X(c.iv)+c.dt*a;
next=dualarm.projectJoints(c,raw);
out=dualarm.jointOutput(c,X,Ranchor);
h=1e-6;
Dend=zeros(24); Draw=zeros(24); C=zeros(24);
for j=1:24
    perturb=zeros(24,1); perturb(j)=h;
    Dend(:,j)=(dualarm.projectJoints(c,raw+perturb)-next)/h;
    trial=dualarm.projectJoints(c,X+perturb);
    [Ft,bt]=dualarm.jointDynamics(c,trial);
    at=Ft*u+bt;
    trialRaw=trial;
    trialRaw(c.iq)=trial(c.iq)+c.dt*trial(c.iv)+0.5*c.dt^2*at;
    trialRaw(c.iv)=trial(c.iv)+c.dt*at;
    Draw(:,j)=(trialRaw-raw)/h;
    C(:,j)=(dualarm.jointOutput(c,trial,Ranchor)-out)/h;
end
Uraw=zeros(24,12);
Uraw(c.iq,:)=0.5*c.dt^2*F;
Uraw(c.iv,:)=c.dt*F;
A=Dend*Draw; B=Dend*Uraw;
end
