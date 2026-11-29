function figs=plot_transport3(log,outputDir)
% Three figures. State t includes the terminal sample, commands use t(k).
if ~isfolder(outputDir), mkdir(outputDir); end
t=log.time; tk=t(1:end-1); figs=gobjects(3,1);
figs(1)=figure('Name','XYZ tracking errors','Color','w');
panels=tiledlayout(3,1,'TileSpacing','compact');
labels={'x','y','z'}; colors=lines(3);
for i=1:3
    nexttile; plot(t,1e3*log.xyzError(:,i),'LineWidth',1.4,'Color',colors(i,:));
    yline(0,':'); ylabel(sprintf('e_%s (mm)',labels{i})); grid on
end
xlabel('Time (s)'); title(panels,'Rod tracking error (actual - reference)');
figs(2)=figure('Name','3D rod trajectory','Color','w');
ax=axes(figs(2)); hold(ax,'on');
plot3(ax,log.refXYZ(:,1),log.refXYZ(:,2),log.refXYZ(:,3),'--','LineWidth',2.1);
plot3(ax,log.xyz(:,1),log.xyz(:,2),log.xyz(:,3),'-','LineWidth',1.15);
plot3(ax,log.xyz(1,1),log.xyz(1,2),log.xyz(1,3),'ko','MarkerFaceColor','w');
grid(ax,'on'); axis(ax,'equal'); view(ax,35,25);
xlabel(ax,'World x (m)'); ylabel(ax,'World y (m)'); zlabel(ax,'World z (m)');
legend(ax,'Reference','Actual','Initial COM','Location','best');
title(ax,'Rod centre of mass in world coordinates');
figs(3)=figure('Name','Torque and attitude','Color','w');
tiledlayout(2,1,'TileSpacing','compact');
nexttile; plot(tk,100*log.utilization,'LineWidth',1.1); hold on; yline(100,':');
grid on; ylabel('Peak torque use (%)'); legend('Left','Right','Limit','Location','best');
nexttile; plot(t,log.attitudeDeg,'LineWidth',1.4); grid on
ylabel('Attitude error (deg)'); xlabel('Time (s)');
names={'01_xyz_tracking_errors','02_3d_trajectory','03_torque_and_attitude'};
for i=1:numel(figs)
    savefig(figs(i),fullfile(outputDir,[names{i} '.fig']));
    exportgraphics(figs(i),fullfile(outputDir,[names{i} '.png']),'Resolution',160);
end
end
