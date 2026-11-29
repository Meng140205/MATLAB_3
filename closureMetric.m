function residual=closureMetric(c,X)
% Independent left-minus-right, units [m;rad;m/s;rad/s].
[T1,J1]=dualarm.objectKinematics(c.arms{1},X(1:6),c.tipToRod{1});
[T2,J2]=dualarm.objectKinematics(c.arms{2},X(13:18),c.tipToRod{2});
gap=T1(1:3,4)-T2(1:3,4);
angle=dualarm.rotLog(T1(1:3,1:3)*T2(1:3,1:3)');
v=J1*X(7:12)-J2*X(19:24);
residual=[norm(gap);norm(angle);norm(v(1:3));norm(v(4:6))];
end
