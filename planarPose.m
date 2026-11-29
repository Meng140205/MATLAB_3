function [rod,twist,phase] = planarPose(path,time)
% World-frame COM and twist. The literal formula takes physical seconds.
rod=path.rod0;
if strcmp(path.mode,'world')
    phase=time; phaseRate=1;
    origin=[0;0];
else
    s=min(1,max(0,time/path.duration));
    phase=path.phaseEnd*(10*s^3-15*s^4+6*s^5);
    phaseRate=(path.phaseEnd/path.duration)*30*s^2*(1-s)^2;
    origin=path.rod0(1:2,4)-[0;1];
end
rod(1:2,4)=origin+[0.1*sin(phase)+0.2*phase;cos(0.3*phase)];
twist=[(0.1*cos(phase)+0.2)*phaseRate;-0.3*sin(0.3*phase)*phaseRate;zeros(4,1)];
end
