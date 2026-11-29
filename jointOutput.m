function [out,rod] = jointOutput(c,X,Ranchor)
[rod,Jphi]=dualarm.objectKinematics(c.arms{1},X(1:6),c.tipToRod{1});
[y,physical]=dualarm.poseOutput(rod,Jphi*X(7:12),Ranchor);
out=[y;physical];
end
