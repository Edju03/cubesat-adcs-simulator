% PID Controller Test
clear; clc; close all;

addpath('config');
run('config/adcs_hardware_config.m');

J = I;  % Total inertia including wheels
invJ = inv(J);

% PID Gains
wn = 0.5;
zeta = 0.7;
Kp = wn^2 * J;
Kd = 2*zeta*wn * J;
Ki = 1e-5 * J;

% Simulation
dt = 0.01;
t = 0:dt:300;
N = length(t);

q = [1; 0; 0; 0];
w = [0.05; -0.02; 0.03];
int_err = zeros(3,1);

err = zeros(1,N);
w_hist = zeros(3,N);
u_hist = zeros(3,N);

for k = 1:N
    q_err = q;
    if q_err(1) < 0, q_err = -q_err; end
    theta = 2*q_err(2:4);

    err(k) = 2*acos(min(abs(q(1)),1))*180/pi;
    w_hist(:,k) = w;

    int_err = int_err + theta*dt;
    int_err = max(min(int_err, 0.5), -0.5);
    u = -Kp*theta - Kd*w - Ki*int_err;
    u = max(min(u, maxTorque), -maxTorque);
    u_hist(:,k) = u;

    Omega = [0 -w(1) -w(2) -w(3); w(1) 0 w(3) -w(2); w(2) -w(3) 0 w(1); w(3) w(2) -w(1) 0];
    q = q + 0.5*dt*Omega*q;
    q = q/norm(q);
    w = w + dt*invJ*(u - cross(w, J*w));
end

% Plot Results
figure('Position', [100 100 800 600]);

subplot(3,1,1);
semilogy(t, err, 'b', 'LineWidth', 1.5);
grid on; xlabel('Time (s)'); ylabel('Error (deg)');
title('Pointing Error'); ylim([1e-3 100]);

subplot(3,1,2);
plot(t, w_hist'*180/pi, 'LineWidth', 1.5);
grid on; xlabel('Time (s)'); ylabel('Rate (deg/s)');
legend('p','q','r'); title('Angular Rates');

subplot(3,1,3);
plot(t, u_hist'*1000, 'LineWidth', 1.5); hold on;
yline(maxTorque*1000, 'r--'); yline(-maxTorque*1000, 'r--');
grid on; xlabel('Time (s)'); ylabel('Torque (mN-m)');
legend('u_x','u_y','u_z','Limit'); title('Control Torques');

sgtitle('PID Controller');

% Performance
idx_settled = find(err < 1, 1, 'first');
settling_time = t(idx_settled);
control_effort = sum(vecnorm(u_hist).^2) * dt;
saturation_pct = sum(any(abs(u_hist) >= maxTorque*0.99, 1)) / N * 100;

fprintf('Final error: %.4f deg\n', err(end));
fprintf('Settling time: %.1f s\n', settling_time);
fprintf('Control effort: %.6f\n', control_effort);
fprintf('Saturation: %.1f%%\n', saturation_pct);
