function result=solveJointMPC(c,X,Ubar,previous,refs,Ranchor)
% Condensed time-varying QP. Variables du are offsets from the shifted
% nominal torques, not consecutive torque differences. P=Q.
N=c.N; n=12*N;
q0=X(c.iq);
initialOut=dualarm.jointOutput(c,X,Ranchor);
lo=[max(c.lower+.01,q0-.15);-0.2*ones(12,1); ...
    initialOut(13:15)-.03;-.10*ones(3,1);-.05*ones(3,1);-.10*ones(3,1)];
hi=[min(c.upper-.01,q0+.15);0.2*ones(12,1); ...
    initialOut(13:15)+.03;.10*ones(3,1);.05*ones(3,1);.10*ones(3,1)];
% Each successive 36-row box covers 12 positions, 12 speeds, 12 rod outputs.
box=zeros(36*(N+1),n); centre=zeros(36*(N+1),1);
S=zeros(24,n); Xbar=X;
jointNodes=zeros(24,N+1); sensitivity=zeros(24,n,N+1);
Rseq=repmat(c.R,N,1);
H=diag(Rseq); f=Rseq.*Ubar(:);
for j=1:N+1
    if j<=N
        [next,A,B,out,C]=dualarm.linearStage(c,Xbar,Ubar(:,j),Ranchor);
    else
        out=dualarm.jointOutput(c,Xbar,Ranchor);
        C=zeros(24,24);
        for col=1:12 % left arm determines the terminal output on the tangent space
            probe=Xbar; probe(col)=probe(col)+1e-6;
            C(:,col)=(dualarm.jointOutput(c,probe,Ranchor)-out)/1e-6;
        end
    end
    Y=C*S;
    errorY=out(1:12)-refs(:,j);
    Ycost=Y(1:12,:);
    H=H+Ycost'*(c.Q.*Ycost);
    f=f+Ycost'*(c.Q.*errorY);
    rows=(j-1)*36+(1:36);
    box(rows,:)=[S(c.iq,:);S(c.iv,:);Y(13:24,:)];
    centre(rows)=[Xbar(c.iq);Xbar(c.iv);out(13:24)];
    jointNodes(:,j)=Xbar; sensitivity(:,:,j)=S;
    if j<=N
        S=A*S;
        cols=(j-1)*12+(1:12); S(:,cols)=S(:,cols)+B;
        Xbar=next;
    end
end
D=kron(eye(N)-diag(ones(N-1,1),-1),eye(12));
dbar=D*Ubar(:); dbar(1:12)=dbar(1:12)-previous;
Aineq=[box;-box;D;-D];
rhs=[repmat(hi,N+1,1)-centre;centre-repmat(lo,N+1,1);...
    18*c.dt-dbar;18*c.dt+dbar];
limits=repmat(c.limits,N,1); lb=-limits-Ubar(:); ub=limits-Ubar(:);
H=(H+H')/2;
clock=tic;
unconstrained=-(H\f);
if all(isfinite(unconstrained)) && max([Aineq*unconstrained-rhs;...
        lb-unconstrained;unconstrained-ub])<=1e-9
    du=unconstrained;
else
    [du,~,flag]=quadprog(H,f,Aineq,rhs,[],[],lb,ub,[],c.qpOptions);
    if isempty(du) || flag<=0 || any(~isfinite(du))
        error('V3:QP','Joint MPC quadprog exit flag %d.',flag);
    end
end
result.solveTime=toc(clock);
result.violation=max([0;Aineq*du-rhs;lb-du;du-ub]);
if result.violation>1e-6
    error('V3:Constraint','QP maximum violation %.4g.',result.violation);
end
result.U=Ubar+reshape(du,12,N);
result.nodes=jointNodes;
for j=1:N+1
    result.nodes(:,j)=jointNodes(:,j)+sensitivity(:,:,j)*du;
end
end
