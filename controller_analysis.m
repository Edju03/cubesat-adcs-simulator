% PID vs LQR frequency response analysis
clear; clc; close all;

addpath('config');
run('config/adcs_hardware_config.m');

J = I;
J_axis = J(1,1);
s = tf('s');

% Plant (double integrator)
G = 1/(J_axis * s^2);

% PID
wn = 0.5;
zeta = 0.7;
Kp = wn^2 * J_axis;
Kd = 2*zeta*wn * J_axis;
Ki = 1e-5 * J_axis;
C_pid = Kp + Kd*s + Ki/s;

% LQR
A = [0 1; 0 0];
B = [0; 1/J_axis];
Q_lqr = diag([1, 1]);
R_lqr = 100;
K_lqr = lqr(A, B, Q_lqr, R_lqr);
C_lqr = K_lqr(1) + K_lqr(2)*s;

L_pid = C_pid * G;
L_lqr = C_lqr * G;
T_pid = feedback(L_pid, 1);
T_lqr = feedback(L_lqr, 1);

figure('Name', 'Open-Loop Bode');
bode(L_pid, 'b', L_lqr, 'r');
grid on;
legend('PID', 'LQR', 'Location', 'southwest');
title('Open-Loop Bode');

figure('Name', 'Closed-Loop Bode');
bode(T_pid, 'b', T_lqr, 'r');
grid on;
legend('PID', 'LQR', 'Location', 'southwest');
title('Closed-Loop Bode');

figure('Name', 'Nyquist');
nyquist(L_pid, 'b', L_lqr, 'r');
grid on;
legend('PID', 'LQR');
title('Nyquist Diagram');

figure('Name', 'Root Locus PID');
rlocus(L_pid);
grid on;
title('Root Locus - PID');

figure('Name', 'Root Locus LQR');
rlocus(L_lqr);
grid on;
title('Root Locus - LQR');

figure('Name', 'Margins PID');
margin(L_pid);
grid on;
title('Stability Margins - PID');

figure('Name', 'Margins LQR');
margin(L_lqr);
grid on;
title('Stability Margins - LQR');

figure('Name', 'Step Response');
step(T_pid, 'b', T_lqr, 'r', 60);
grid on;
legend('PID', 'LQR', 'Location', 'southeast');
title('Step Response');
xlabel('Time (s)');
ylabel('Angle (rad)');

[Gm_pid, Pm_pid, Wcg_pid, Wcp_pid] = margin(L_pid);
[Gm_lqr, Pm_lqr, Wcg_lqr, Wcp_lqr] = margin(L_lqr);

poles_pid = pole(T_pid);
poles_lqr = pole(T_lqr);

info_pid = stepinfo(T_pid);
info_lqr = stepinfo(T_lqr);

fprintf('\n                        PID          LQR\n');
fprintf('Phase Margin          %5.1f deg    %5.1f deg\n', Pm_pid, Pm_lqr);
fprintf('Crossover Freq        %5.3f rad/s  %5.3f rad/s\n', Wcp_pid, Wcp_lqr);
fprintf('Gain Margin           %5.1f dB     %5.1f dB\n', 20*log10(Gm_pid), 20*log10(Gm_lqr));
fprintf('Rise Time             %5.1f s      %5.1f s\n', info_pid.RiseTime, info_lqr.RiseTime);
fprintf('Settling Time         %5.1f s      %5.1f s\n', info_pid.SettlingTime, info_lqr.SettlingTime);
fprintf('Overshoot             %5.1f %%      %5.1f %%\n', info_pid.Overshoot, info_lqr.Overshoot);
fprintf('Peak Time             %5.1f s      %5.1f s\n', info_pid.PeakTime, info_lqr.PeakTime);
fprintf('Bandwidth             %5.3f rad/s  %5.3f rad/s\n', bandwidth(T_pid), bandwidth(T_lqr));
fprintf('Stable                  %d            %d\n', isstable(T_pid), isstable(T_lqr));

fprintf('\nGains\n');
fprintf('PID: Kp=%.4f, Kd=%.4f, Ki=%.2e\n', Kp, Kd, Ki);
fprintf('LQR: K=[%.4f, %.4f]\n', K_lqr(1), K_lqr(2));

fprintf('\nPoles\n');
fprintf('PID: '); disp(poles_pid');
fprintf('LQR: '); disp(poles_lqr');
