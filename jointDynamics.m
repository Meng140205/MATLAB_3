function [F,b,internalMap,staticTorque] = jointDynamics(c,X)
% Eq. (16), evaluated in world twist/physical wrench coordinates at the COM.
% Both sides undergo the same invertible coordinate change from the paper.
Maug=cell(1,2); Jphi=cell(1,2); offset=cell(1,2);
bias=zeros(12,1); staticTorque=zeros(12,1);
for side=1:2
    rows=(1:6)+6*(side-1);
    stateBase=12*(side-1);
    q=X(stateBase+(1:6)); dq=X(stateBase+(7:12));
    [M,h,J,tip,tipBias] = dualarm.armBias(c.arms{side},q,dq);
    rod=tip*c.tipToRod{side};
    r=tip(1:3,4)-rod(1:3,4);
    shift=[eye(3),dualarm.skew(r);zeros(3),eye(3)];
    Jphi{side}=shift*J;
    twist=Jphi{side}*dq; w=twist(4:6);
    offset{side}=shift*tipBias-[cross(w,cross(w,r));zeros(3,1)];
    if side==1
        R=rod(1:3,1:3); Iw=R*c.payload.inertia*R';
        Mo=dualarm.blockDiagonal(c.payload.mass*eye(3),Iw);
        weight=[0;0;c.payload.mass*9.81;0;0;0];
        ho=weight+[zeros(3,1);cross(w,Iw*w)];
    end
    Jp=Jphi{side};
    Maug{side}=M+0.5*(Jp'*Mo*Jp);
    bias(rows)=h+0.5*Jp'*(Mo*offset{side}+ho);
    % Used exclusively at the zero-velocity initial configuration.
    staticTorque(rows)=h+0.5*Jp'*weight;
end
D=[Jphi{1},-Jphi{2}];
K=[dualarm.blockDiagonal(Maug{:}),-D';D,zeros(6)];
sol=K\[eye(12),-bias;zeros(6,12),offset{2}-offset{1}];
F=sol(1:12,1:12); b=sol(1:12,13); internalMap=sol(13:18,:);
end
