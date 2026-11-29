function [X,residual] = projectJoints(c,X)
% Euclidean projection to the local closed-chain branch (position, then rate).
q = X(c.iq); dq = X(c.iv); qStart = q;
for iteration = 1:12
    [left,J1] = dualarm.objectKinematics(c.arms{1},q(1:6),c.tipToRod{1});
    [right,J2] = dualarm.objectKinematics(c.arms{2},q(7:12),c.tipToRod{2});
    gap = [left(1:3,4)-right(1:3,4); ...
           dualarm.rotLog(left(1:3,1:3)*right(1:3,1:3)')];
    D = [J1,-J2];
    gram = D*D';
    if rcond(gram)<1e-12
        error('V3:Projection','Singular closure Jacobian.');
    end
    % Locally closest point to qStart on the linearized equality.
    correction = qStart-q-D'*(gram\(gap+D*(qStart-q)));
    if norm(gap,inf)<1e-12 && norm(correction,inf)<1e-12
        break
    end
    if iteration==12 || norm(correction,inf)>0.15
        error('V3:Projection','Position projection failed, residual %.3g.',norm(gap,inf));
    end
    q = q+correction;
end
dq = dq-D'*(gram\(D*dq));
X(c.iq) = q; X(c.iv) = dq;
if nargout>1
    residual = [norm(gap(1:3));norm(gap(4:6));norm(D*dq)];
end
end
