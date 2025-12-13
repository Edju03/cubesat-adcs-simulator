% Compare PID: Perfect State vs EKF vs Raw Noisy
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

rng(42);

phi0 = 10 * pi/180;
q_init = [cos(phi0/2); sin(phi0/2); 0; 0];
w_init = [0.01; -0.01; 0.005];

q_target = [1; 0; 0; 0];
w_target = [0; 0; 0];

J = I;
invJ = inv(J);

B_inertial = [2e-5; 1e-5; -4e-5];

% EKF setup
hardware.spacecraft.inertia = I;
hardware.rw.max_speed = maxSpeed;
hardware.R_ekf = R_ekf;
hardware.Q_ekf_simple = Q_ekf_simple;

% Run 1: PID + Perfect State
clear pid_controller
rng(42);

q_true = q_init;
w_true = w_init;
torque_cmd = [0; 0; 0];

error_perfect = zeros(1, N);
torque_perfect = zeros(3, N);

for k = 1:N
    q_err = quatmult(quatconj(q_target), q_true);
    if q_err(1) < 0, q_err = -q_err; end
    error_perfect(k) = 2 * acos(min(abs(q_err(1)), 1)) * 180/pi;

    x_current = [q_true; w_true];
    x_desired = [q_target; w_target];
    [torque_cmd, ~] = pid_controller(x_current, x_desired);
    torque_perfect(:,k) = torque_cmd;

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

% Run 2: PID + EKF
clear pid_controller
rng(42);

q_true = q_init;
w_true = w_init;

phi_est = 15 * pi/180;
q_est = [cos(phi_est/2); sin(phi_est/2); 0; 0];
w_est = [0; 0; 0];
x_ekf = [q_est; w_est];
P_ekf = diag([1e-4, 1e-4, 1e-4, 1e-4, 1e-2, 1e-2, 1e-2]);
torque_cmd = [0; 0; 0];

error_ekf = zeros(1, N);
error_est = zeros(1, N);
torque_ekf = zeros(3, N);

for k = 1:N
    q_err = quatmult(quatconj(q_target), q_true);
    if q_err(1) < 0, q_err = -q_err; end
    error_ekf(k) = 2 * acos(min(abs(q_err(1)), 1)) * 180/pi;

    q_est_err = quatmult(quatconj(x_ekf(1:4)), q_true);
    if q_est_err(1) < 0, q_est_err = -q_est_err; end
    error_est(k) = 2 * acos(min(abs(q_est_err(1)), 1)) * 180/pi;

    R_BI = quat2rotm_local(q_true);
    B_body = R_BI' * B_inertial;
    B_meas = B_body + mag.sigma * randn(3,1);

    q_noise = [sqrt(star.R(1,1)); sqrt(star.R(2,2)); sqrt(star.R(3,3)); sqrt(star.R(4,4))] .* randn(4,1);
    q_meas = q_true + q_noise;
    q_meas = q_meas / norm(q_meas);

    z_meas = [B_meas; q_meas];

    [x_ekf, P_ekf, ~] = ekf_with_hardware(x_ekf, P_ekf, torque_cmd, z_meas, dt, B_inertial, hardware);

    x_current = x_ekf;
    x_desired = [q_target; w_target];
    [torque_cmd, ~] = pid_controller(x_current, x_desired);
    torque_ekf(:,k) = torque_cmd;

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

% Run 3: PID + Raw Noisy
clear pid_controller
rng(42);

q_true = q_init;
w_true = w_init;
torque_cmd = [0; 0; 0];

error_noisy = zeros(1, N);
torque_noisy = zeros(3, N);

for k = 1:N
    q_err = quatmult(quatconj(q_target), q_true);
    if q_err(1) < 0, q_err = -q_err; end
    error_noisy(k) = 2 * acos(min(abs(q_err(1)), 1)) * 180/pi;

    q_noise = [sqrt(star.R(1,1)); sqrt(star.R(2,2)); sqrt(star.R(3,3)); sqrt(star.R(4,4))] .* randn(4,1);
    q_meas = q_true + q_noise;
    q_meas = q_meas / norm(q_meas);

    w_meas = w_true + 0.001 * randn(3,1);
    x_current = [q_meas; w_meas];
    x_desired = [q_target; w_target];
    [torque_cmd, ~] = pid_controller(x_current, x_desired);
    torque_noisy(:,k) = torque_cmd;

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
fprintf('\n=== Settling Time (<1 deg) ===\n');
idx = find(error_perfect < 1, 1, 'first');
if ~isempty(idx), fprintf('Perfect State: %.1f s\n', t(idx)); else, fprintf('Perfect State: Did not settle\n'); end

idx = find(error_ekf < 1, 1, 'first');
if ~isempty(idx), fprintf('PID + EKF:     %.1f s\n', t(idx)); else, fprintf('PID + EKF: Did not settle\n'); end

idx = find(error_noisy < 1, 1, 'first');
if ~isempty(idx), fprintf('Raw Noisy:     %.1f s\n', t(idx)); else, fprintf('Raw Noisy: Did not settle\n'); end

fprintf('\n=== Final Pointing Error ===\n');
fprintf('Perfect State: %.4f deg\n', error_perfect(end));
fprintf('PID + EKF:     %.4f deg\n', error_ekf(end));
fprintf('Raw Noisy:     %.4f deg\n', error_noisy(end));

fprintf('\n=== RMS Error (last 100s) ===\n');
idx_ss = t > 200;
fprintf('Perfect State: %.4f deg\n', rms(error_perfect(idx_ss)));
fprintf('PID + EKF:     %.4f deg\n', rms(error_ekf(idx_ss)));
fprintf('Raw Noisy:     %.4f deg\n', rms(error_noisy(idx_ss)));

% Plot
figure('Position', [100 100 1000 700]);

subplot(2,2,1);
semilogy(t, error_perfect, 'b', 'LineWidth', 1.5); hold on;
semilogy(t, error_ekf, 'r', 'LineWidth', 1.5);
semilogy(t, error_noisy, 'g', 'LineWidth', 1);
yline(1, 'k--'); yline(0.1, 'k:');
grid on; xlabel('Time (s)'); ylabel('Error (deg)');
legend('Perfect State', 'PID + EKF', 'Raw Noisy', 'Location', 'northeast');
title('Pointing Error');
ylim([1e-3 20]);

subplot(2,2,2);
semilogy(t, error_est, 'm', 'LineWidth', 1.5);
grid on; xlabel('Time (s)'); ylabel('Estimation Error (deg)');
title('EKF Estimation Error');
ylim([1e-3 10]);

subplot(2,2,3);
plot(t, torque_perfect(1,:)*1000, 'b', 'LineWidth', 1); hold on;
plot(t, torque_ekf(1,:)*1000, 'r', 'LineWidth', 1);
plot(t, torque_noisy(1,:)*1000, 'g', 'LineWidth', 0.5);
yline(2, 'k--'); yline(-2, 'k--');
grid on; xlabel('Time (s)'); ylabel('Torque X (mN-m)');
legend('Perfect', 'EKF', 'Noisy', 'Location', 'northeast');
title('Control Torque (X-axis)');

subplot(2,2,4);
idx_zoom = t > 200;
semilogy(t(idx_zoom), error_perfect(idx_zoom), 'b', 'LineWidth', 1.5); hold on;
semilogy(t(idx_zoom), error_ekf(idx_zoom), 'r', 'LineWidth', 1.5);
semilogy(t(idx_zoom), error_noisy(idx_zoom), 'g', 'LineWidth', 1);
grid on; xlabel('Time (s)'); ylabel('Error (deg)');
legend('Perfect State', 'PID + EKF', 'Raw Noisy', 'Location', 'northeast');
title('Steady-State Error');
ylim([1e-3 1]);

sgtitle('EKF Comparison');

function q_out = quatmult(q1, q2)
    q_out = [q1(1)*q2(1) - q1(2)*q2(2) - q1(3)*q2(3) - q1(4)*q2(4);
             q1(1)*q2(2) + q1(2)*q2(1) + q1(3)*q2(4) - q1(4)*q2(3);
             q1(1)*q2(3) - q1(2)*q2(4) + q1(3)*q2(1) + q1(4)*q2(2);
             q1(1)*q2(4) + q1(2)*q2(3) - q1(3)*q2(2) + q1(4)*q2(1)];
end

function q_conj = quatconj(q)
    q_conj = [q(1); -q(2); -q(3); -q(4)];
end

function R = quat2rotm_local(q)
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);
    R = [1-2*(q2^2+q3^2),   2*(q1*q2-q0*q3),   2*(q1*q3+q0*q2);
         2*(q1*q2+q0*q3),   1-2*(q1^2+q3^2),   2*(q2*q3-q0*q1);
         2*(q1*q3-q0*q2),   2*(q2*q3+q0*q1),   1-2*(q1^2+q2^2)];
end
