function [rod,Jphi] = objectKinematics(arm,q,tipToRod)
% Reconstruct the rod COM pose and its world geometric Jacobian from one arm.
[tip,J] = dualarm.armGeometry(arm,q);
rod = tip*tipToRod;
lever = tip(1:3,4)-rod(1:3,4);
Jphi = [J(1:3,:)+dualarm.skew(lever)*J(4:6,:); J(4:6,:)];
end
