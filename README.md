# Transport3 平面协同搬运

固定基座双机械臂力矩 MPC，MATLAB R2023b + Optimization Toolbox。解压后进入包含 run_planar_transport.m、+dualarm 和 model_data 的目录。主入口为 run_planar_transport，原入口 run_closed_loop_30cm 也转到本实验。

## 参考轨迹与运行

在 MATLAB 命令窗口运行：

~~~matlab
% 默认：对齐当前抓持点的平面曲线，60 s 运动 + 2 s 保持
report = run_planar_transport;

% 如需对照未经平移、按世界坐标和物理时间给出的原始指令
reportWorld = run_planar_transport('referenceMode','world');
~~~

可选 world 模式严格使用 x=0.1*sin(t)+0.2*t、y=cos(0.3*t)、z=z0，包括 MPC 预测窗内各节点的参考位置及其解析速度。z0 和参考姿态取自初始杆位姿。初始杆质心为 (0.000002, 0.299657, 1.271050) m，故原式起点已有约 700.343 mm 的位置误差。起点的 x 参考速度为 0.30 m/s，原 MPC 的各轴上限是 0.05 m/s，x 参考坐标随时间持续增长。这组设置用于观察有约束系统追踪不可达目标时的表现。它没有可行的全程关节参考，关节参考偏差记为 NaN。按原式运行时不设终点静止条件。

默认 anchored 模式沿同一曲线的有限区段运动。取 s=clip(t/60,0,1)，u=10s³−15s⁴+6s⁵。世界坐标为 x=x0+0.1*sin(u)+0.2*u、y=y0+cos(0.3*u)−1、z=z0。起止速度为零，终点相对于抓持起点移动约 (+284.15,−44.66,0) mm。采用 61 点双臂逆运动学与 PCHIP 检查连续关节路径。原第二版 QP 的对照入口也可配合此模式运行：

~~~matlab
baseline = run_planar_transport('controller','v2','referenceMode','anchored','makePlots',false);
~~~

两步冒烟测试与完整实验使用不同的输出目录：

~~~matlab
s = run_planar_transport('referenceMode','anchored','simDuration',0.10, ...
    'makePlots',false,'outputDir',fullfile(pwd,'smoke'));
assert(s.completed,'%s',s.stopReason)
report = run_planar_transport('referenceMode','anchored');
~~~

## 结果

默认存入 results/planar_world/v3 或 results/planar_anchored/v3。CSV 包含实际与参考的三个世界坐标、三向误差及姿态误差。planar_tracking.mat 保存完整状态、控制与诊断。report.completed 表示仿真跑完请求的时长，report.accepted 表示达到跟踪与力矩验收条件。若 MPC 不可行，保存最后有效时刻与 stopReason。report.peakHeightDrift_mm 是相对于实际初始高度的最大漂移，report.finalError_mm 是终点的三维误差。求解和控制耗时只记日志。

1. 01_xyz_tracking_errors：x、y、z 三方向实际减参考误差，单位 mm。
2. 02_3d_trajectory：世界坐标下杆质心的参考与实际轨迹，三个轴等比例，标出初始质心。
3. 03_torque_and_attitude：左右臂峰值力矩使用率及杆姿态误差角。

每图分别导出 PNG 和可编辑的 FIG。闭环对象、关节力矩输入、跟踪与力矩幅值代价以及速度和力矩硬约束沿用第三版。
