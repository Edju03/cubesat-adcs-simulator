% Test EKF with Hardware Configuration
clear; clc; close all;

addpath('src/estimation/');
addpath('config/');

run('config/adcs_hardware_config.m');

hardware.spacecraft = spacecraft;
hardware.rw = rw;
hardware.R_ekf = R_ekf;
hardware.Q_ekf_simple = Q_ekf_simple;

% Simulation parameters
dt = 0.1;
t_final = 60;
t = 0:dt:t_final;
N = length(t);

% Initial conditions
q_true = [1; 0; 0; 0];
w_true = [0.01; 0.02; -0.01];

q_est = [0.99; 0.01; 0.01; 0.01];
q_est = q_est / norm(q_est);
w_est = [0; 0; 0];

x_est = [q_est; w_est];
P = diag([1e-4*ones(1,4), 1e-3*ones(1,3)]);

% Storage
x_true_hist = zeros(7, N);
x_est_hist = zeros(7, N);
P_hist = zeros(7, 7, N);
x_true_hist(:,1) = [q_true; w_true];
x_est_hist(:,1) = x_est;
P_hist(:,:,1) = P;

% Environment
B_inertial = [2e-5; 1e-5; -4e-5];
u = zeros(3,1);

% Sensor noise
mag_noise_std = sqrt(mag.R(1,1));
star_noise_std = sqrt(star.R(1,1));
gyro_noise_std = sqrt(imu.gyro.R(1,1));

for k = 2:N
    q = x_true_hist(1:4, k-1);
    w = x_true_hist(5:7, k-1);

    q_dot = 0.5 * [-q(2)*w(1) - q(3)*w(2) - q(4)*w(3);
                    q(1)*w(1) - q(4)*w(2) + q(3)*w(3);
                    q(4)*w(1) + q(1)*w(2) - q(2)*w(3);
                   -q(3)*w(1) + q(2)*w(2) + q(1)*w(3)];

    J = spacecraft.inertia;
    Jw = J * w;
    w_cross_Jw = [w(2)*Jw(3) - w(3)*Jw(2);
                  w(3)*Jw(1) - w(1)*Jw(3);
                  w(1)*Jw(2) - w(2)*Jw(1)];

    T_dist = disturbances.total_rms * randn(3,1);

    w_dot = J \ (u - w_cross_Jw + T_dist);

    q_new = q + dt * q_dot;
    q_new = q_new / norm(q_new);
    w_new = w + dt * w_dot;

    x_true_hist(:, k) = [q_new; w_new];

    % Measurements
    R_BI = quat2rotm_ekf([q_new(1), q_new(2), q_new(3), q_new(4)]);
    B_body_true = R_BI' * B_inertial;
    B_meas = B_body_true + mag_noise_std * randn(3,1);

    q_noise = [sqrt(star.R(1,1)) * randn(1,1);
               sqrt(star.R(2,2)) * randn(1,1);
               sqrt(star.R(3,3)) * randn(1,1);
               sqrt(star.R(4,4)) * randn(1,1)];
    q_meas = q_new + q_noise;
    q_meas = q_meas / norm(q_meas);
    z_meas = [B_meas; q_meas];

    % EKF update
    [x_est, P, K] = ekf_with_hardware(x_est_hist(:,k-1), P_hist(:,:,k-1), ...
                                       u, z_meas, dt, B_inertial, hardware);

    x_est_hist(:, k) = x_est;
    P_hist(:,:,k) = P;
end

% Analysis
q_true_hist = x_true_hist(1:4, :);
q_est_hist = x_est_hist(1:4, :);

q_error = zeros(1, N);
for k = 1:N
    q_err = quatmultiply(quatconj(q_true_hist(:,k)'), q_est_hist(:,k)')';
    q_error(k) = 2 * acos(abs(q_err(1))) * 180/pi;
end

w_error = x_true_hist(5:7, :) - x_est_hist(5:7, :);
w_error_norm = vecnorm(w_error) * 180/pi;

% Plotting
figure('Position', [100 100 1200 800]);

subplot(3,2,1);
plot(t, q_error, 'LineWidth', 2);
hold on;
plot(t, 2*acos(1-squeeze(P_hist(1,1,:))')*180/pi, 'r--', 'LineWidth', 1);
grid on;
xlabel('Time (s)');
ylabel('Attitude Error (deg)');
title('Attitude Estimation Error');
legend('Error', '1σ bound', 'Location', 'best');

subplot(3,2,2);
plot(t, x_true_hist(5:7, :)'*180/pi, 'LineWidth', 2);
hold on;
plot(t, x_est_hist(5:7, :)'*180/pi, '--', 'LineWidth', 1.5);
grid on;
xlabel('Time (s)');
ylabel('Angular Velocity (deg/s)');
title('Angular Velocity Estimation');
legend('True ωx', 'True ωy', 'True ωz', ...
       'Est ωx', 'Est ωy', 'Est ωz', 'Location', 'best');

subplot(3,2,3);
plot(t, w_error_norm, 'LineWidth', 2);
hold on;
plot(t, sqrt(squeeze(P_hist(5,5,:)))*180/pi, 'r--', 'LineWidth', 1);
grid on;
xlabel('Time (s)');
ylabel('Rate Error (deg/s)');
title('Angular Rate Error');
legend('Error norm', '1σ bound (x-axis)', 'Location', 'best');

subplot(3,2,4);
plot(t, q_true_hist', 'LineWidth', 2);
hold on;
plot(t, q_est_hist', '--', 'LineWidth', 1.5);
grid on;
xlabel('Time (s)');
ylabel('Quaternion');
title('Quaternion Components');
legend('q0 true', 'q1 true', 'q2 true', 'q3 true', ...
       'q0 est', 'q1 est', 'q2 est', 'q3 est', 'Location', 'best');

subplot(3,2,5);
P_trace = squeeze(sum(sum(P_hist, 1), 2));
semilogy(t, P_trace, 'LineWidth', 2);
grid on;
xlabel('Time (s)');
ylabel('Trace(P)');
title('Covariance Trace');

subplot(3,2,6);
text(0.1, 0.8, sprintf('Spacecraft mass: %.2f kg', spacecraft.mass), 'FontSize', 10);
text(0.1, 0.6, sprintf('Star tracker: %.0f"/%.0f" (cross/roll)', ...
    star.accuracy_cross*180/pi*3600, star.accuracy_roll*180/pi*3600), 'FontSize', 10);
text(0.1, 0.4, sprintf('Mean attitude error: %.3f deg', mean(q_error(round(N/2):end))), 'FontSize', 10);
text(0.1, 0.2, sprintf('Mean rate error: %.3f deg/s', mean(w_error_norm(round(N/2):end))), 'FontSize', 10);
axis off;

sgtitle('EKF Performance');

function R = quat2rotm_ekf(q)
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);
    R = [1-2*(q2^2+q3^2),   2*(q1*q2-q0*q3),   2*(q1*q3+q0*q2);
         2*(q1*q2+q0*q3),   1-2*(q1^2+q3^2),   2*(q2*q3-q0*q1);
         2*(q1*q3-q0*q2),   2*(q2*q3+q0*q1),   1-2*(q1^2+q2^2)];
end