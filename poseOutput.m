function [y,physical] = poseOutput(T,twist,Ranchor)
% Local ZYX chart stored as [roll,pitch,yaw]; own physical angular velocity.
R=T(1:3,1:3);
pitch=atan2(-R(3,1),hypot(R(1,1),R(2,1)));
roll=atan2(R(3,2),R(3,3));
yaw=atan2(R(2,1),R(1,1));
E=[cos(yaw)*cos(pitch), -sin(yaw), 0; ...
   sin(yaw)*cos(pitch),  cos(yaw), 0; -sin(pitch),0,1];
if abs(cos(pitch))<1e-5, error('V3:Chart','Singular ZYX chart.'); end
y=[T(1:3,4);roll;pitch;yaw;twist(1:3);E\twist(4:6)];
physical=[T(1:3,4);dualarm.rotLog(R*Ranchor');twist];
end
