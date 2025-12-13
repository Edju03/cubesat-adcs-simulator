% PID Controller with EKF State Estimation
clear; clc; close all;

addpath('src/estimation');
addpath('src/control');
addpath('config');

run('config/adcs_hardware_config.m');

clear pid_controller

% Simulation parameters
dt = 0.1;
t_final = 300;
t = 0:dt:t_final;
N = length(t);

% Initial conditions
phi0 = 10 * pi/180;
q_true = [cos(phi0/2); sin(phi0/2); 0; 0];
w_true = [0.01; -0.01; 0.005];

% EKF initial estimate (with error)
phi_est = 15 * pi/180;
q_est = [cos(phi_est/2); sin(phi_est/2); 0; 0];
w_est = [0; 0; 0];
x_ekf = [q_est; w_est];
P_ekf = diag([1e-4, 1e-4, 1e-4, 1e-4, 1e-2, 1e-2, 1e-2]);

q_target = [1; 0; 0; 0];
w_target = [0; 0; 0];
torque_cmd = [0; 0; 0];

% EKF setup
hardware.spacecraft.inertia = I;
hardware.rw.max_speed = maxSpeed;
hardware.R_ekf = R_ekf;
hardware.Q_ekf_simple = Q_ekf_simple;

B_inertial = [2e-5; 1e-5; -4e-5];

% Storage
q_true_hist = zeros(4, N);
w_true_hist = zeros(3, N);
q_est_hist = zeros(4, N);
w_est_hist = zeros(3, N);
torque_hist = zeros(3, N);
error_hist = zeros(1, N);

J = I;
invJ = inv(J);

for k = 1:N
    q_true_hist(:,k) = q_true;
    w_true_hist(:,k) = w_true;
    q_est_hist(:,k) = x_ekf(1:4);
    w_est_hist(:,k) = x_ekf(5:7);

    % Pointing error
    q_err = quatmult(quatconj(q_target), q_true);
    if q_err(1) < 0, q_err = -q_err; end
    error_hist(k) = 2 * acos(min(abs(q_err(1)), 1)) * 180/pi;

    % Sensor measurements
    R_BI = quat2rotm_sim(q_true);
    B_body = R_BI' * B_inertial;
    B_meas = B_body + mag.sigma * randn(3,1);

    q_noise = [sqrt(star.R(1,1)); sqrt(star.R(2,2)); sqrt(star.R(3,3)); sqrt(star.R(4,4))] .* randn(4,1);
    q_meas = q_true + q_noise;
    q_meas = q_meas / norm(q_meas);

    z_meas = [B_meas; q_meas];

    % EKF update
    [x_ekf, P_ekf, ~] = ekf_with_hardware(x_ekf, P_ekf, torque_cmd, z_meas, dt, B_inertial, hardware);

    % PID control using EKF estimate
    x_current = x_ekf;
    x_desired = [q_target; w_target];
    [torque_cmd, ~] = pid_controller(x_current, x_desired);
    torque_hist(:,k) = torque_cmd;

    % Dynamics
    if k < N
        Omega = [0, -w_true(1), -w_true(2), -w_true(3);
                 w_true(1), 0, w_true(3), -w_true(2);
                 w_true(2), -w_true(3), 0, w_true(1);
                 w_true(3), w_true(2), -w_true(1), 0];
        q_dot = 0.5 * Omega * q_true;

        Jw = J * w_true;
        T_dist = disturbances.total_rms * randn(3,1);
        w_dot = invJ * (torque_cmd - cross(w_true, Jw) + T_dist);

        q_true = q_true + dt * q_dot;
        q_true = q_true / norm(q_true);
        w_true = w_true + dt * w_dot;
    end
end

% Results
idx_settled = find(error_hist < 1, 1, 'first');
if ~isempty(idx_settled)
    settling_time = t(idx_settled);
    fprintf('Settling time (<1 deg): %.1f s\n', settling_time);
else
    fprintf('Did not settle below 1 deg\n');
end
fprintf('Final error: %.4f deg\n', error_hist(end));

% Plot
figure('Position', [100 100 800 600]);

subplot(3,1,1);
semilogy(t, error_hist, 'b', 'LineWidth', 1.5);
hold on; yline(1, 'r--'); yline(0.1, 'g--');
grid on; xlabel('Time (s)'); ylabel('Error (deg)');
title('Pointing Error'); ylim([1e-3 10]);

subplot(3,1,2);
plot(t, w_true_hist'*180/pi, 'LineWidth', 1.5);
grid on; xlabel('Time (s)'); ylabel('Rate (deg/s)');
legend('p','q','r'); title('Angular Rates');

subplot(3,1,3);
plot(t, torque_hist'*1000, 'LineWidth', 1.5);
hold on; yline(2, 'r--'); yline(-2, 'r--');
grid on; xlabel('Time (s)'); ylabel('Torque (mN-m)');
legend('u_x','u_y','u_z','Limit'); title('Control Torques');

sgtitle('PID + EKF');

function q_out = quatmult(q1, q2)
    q_out = [q1(1)*q2(1) - q1(2)*q2(2) - q1(3)*q2(3) - q1(4)*q2(4);
             q1(1)*q2(2) + q1(2)*q2(1) + q1(3)*q2(4) - q1(4)*q2(3);
             q1(1)*q2(3) - q1(2)*q2(4) + q1(3)*q2(1) + q1(4)*q2(2);
             q1(1)*q2(4) + q1(2)*q2(3) - q1(3)*q2(2) + q1(4)*q2(1)];
end

function q_conj = quatconj(q)
    q_conj = [q(1); -q(2); -q(3); -q(4)];
end

function R = quat2rotm_sim(q)
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);
    R = [1-2*(q2^2+q3^2),   2*(q1*q2-q0*q3),   2*(q1*q3+q0*q2);
         2*(q1*q2+q0*q3),   1-2*(q1^2+q3^2),   2*(q2*q3-q0*q1);
         2*(q1*q3-q0*q2),   2*(q2*q3+q0*q1),   1-2*(q1^2+q2^2)];
end
