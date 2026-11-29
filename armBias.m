function [M,h,J,tip,tipBias] = armBias(arm,q,dq)
% Same rigid-body model as armEvaluate. Compute C*dq from bias accelerations
% at zero joint acceleration, avoiding numerical derivatives of the arm mass.
T=eye(4); axes=zeros(3,6); origins=zeros(3,6); count=0;
w=zeros(3,1); alpha=w; acc=w; M=zeros(6); h=zeros(6,1);
for k=1:numel(arm.parts)
    part=arm.parts(k);
    displacement=T(1:3,1:3)*part.origin(1:3,4);
    acc=acc+cross(alpha,displacement)+cross(w,cross(w,displacement));
    T=T*part.origin;
    if ~strcmp(part.kind,'fixed')
        count=count+1;
        axis=T(1:3,1:3)*part.axis;
        axes(:,count)=axis; origins(:,count)=T(1:3,4);
        alpha=alpha+cross(w,axis)*dq(count);
        w=w+axis*dq(count);
        S=dualarm.skew(part.axis); angle=q(count);
        T(1:3,1:3)=T(1:3,1:3)*(eye(3)+sin(angle)*S+(1-cos(angle))*S*S);
    end
    if count>0 && part.mass>0
        [M,h]=bodyContribution(M,h,T,part,count,axes,origins,w,alpha,acc);
    end
end
tip=T; J=jacobianAt(T(1:3,4),count,axes,origins); tipBias=[acc;alpha];
for k=1:numel(arm.fingers)
    finger=arm.fingers(k);
    displacement=T(1:3,1:3)*finger.transform(1:3,4);
    fingerAcc=acc+cross(alpha,displacement)+cross(w,cross(w,displacement));
    [M,h]=bodyContribution(M,h,T*finger.transform,finger,count,axes,origins,w,alpha,fingerAcc);
end
M=(M+M')/2;
end

function [M,h]=bodyContribution(M,h,T,body,count,axes,origins,w,alpha,acc)
R=T(1:3,1:3); offset=R*body.com;
J=jacobianAt(T(1:3,4)+offset,count,axes,origins);
Jv=J(1:3,:); Jw=J(4:6,:); Iw=R*body.inertia*R';
M=M+body.mass*(Jv'*Jv)+Jw'*Iw*Jw;
accCOM=acc+cross(alpha,offset)+cross(w,cross(w,offset));
h=h+Jv'*(body.mass*(accCOM+[0;0;9.81]))+Jw'*(Iw*alpha+cross(w,Iw*w));
end

function J=jacobianAt(p,count,axes,origins)
J=zeros(6,6); cols=1:count;
J(1:3,cols)=cross(axes(:,cols),p-origins(:,cols),1);
J(4:6,cols)=axes(:,cols);
end
