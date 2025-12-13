function [x_est, P, K] = ekf_with_hardware(x_prev, P_prev, u, z_meas, dt, B_inertial, hardware)

% State: [q0 q1 q2 q3 wx wy wz]' (quaternion + angular velocity)
% Measurements: [Bx By Bz q0 q1 q2 q3]' (magnetometer + star tracker)

q = x_prev(1:4);
w = x_prev(5:7);
q = q / norm(q);

J = hardware.spacecraft.inertia;
R_meas = hardware.R_ekf;
Q_process = hardware.Q_ekf_simple;

% Prediction Step

% Quaternion kinematics: q_dot = 0.5 * Omega(w) * q
q_pred = q + 0.5 * dt * [-q(2)*w(1) - q(3)*w(2) - q(4)*w(3);
                          q(1)*w(1) - q(4)*w(2) + q(3)*w(3);
                          q(4)*w(1) + q(1)*w(2) - q(2)*w(3);
                         -q(3)*w(1) + q(2)*w(2) + q(1)*w(3)];
q_pred = q_pred / norm(q_pred);

% Angular velocity prediction using Euler's equation: J*w_dot = u - w x (J*w)
Jw = J * w;
w_cross_Jw = cross(w, Jw);
w_dot = J \ (u - w_cross_Jw);
w_pred = w + dt * w_dot;

x_pred = [q_pred; w_pred];

% State transition matrix F (linearized)
F = eye(7);

F(1:4, 5:7) = 0.5 * dt * [-q_pred(2) -q_pred(3) -q_pred(4);
                           q_pred(1) -q_pred(4)  q_pred(3);
                           q_pred(4)  q_pred(1) -q_pred(2);
                          -q_pred(3)  q_pred(2)  q_pred(1)];

skew_w = [0, -w(3), w(2);
          w(3), 0, -w(1);
          -w(2), w(1), 0];
skew_Jw = [0, -Jw(3), Jw(2);
           Jw(3), 0, -Jw(1);
           -Jw(2), Jw(1), 0];
Aww = -J \ (skew_w * J - skew_Jw);
F(5:7, 5:7) = eye(3) + dt * Aww;

P_pred = F * P_prev * F' + Q_process;

% Update Step

% Predicted measurements
R_BI = quat2rotm_local(q_pred);
B_body_pred = R_BI' * B_inertial;
h_pred = [B_body_pred; q_pred];

% Fix quaternion sign
q_meas = z_meas(4:7);
if dot(q_meas, q_pred) < 0
    z_meas(4:7) = -q_meas;
end

% Innovation (measurement - prediction)
y = z_meas - h_pred;

% Measurement Jacobian using finite differences
epsilon = 1e-6;
H = zeros(7, 7);
for i = 1:7
    x_plus = x_pred;
    x_plus(i) = x_plus(i) + epsilon;
    if i <= 4
        x_plus(1:4) = x_plus(1:4) / norm(x_plus(1:4));
    end
    q_plus = x_plus(1:4);
    R_plus = quat2rotm_local(q_plus);
    B_plus = R_plus' * B_inertial;
    h_plus = [B_plus; q_plus];
    H(:, i) = (h_plus - h_pred) / epsilon;
end

% Kalman gain
S = H * P_pred * H' + R_meas;
S = S + 1e-10 * eye(7);
K = P_pred * H' / S;

% State update
x_est = x_pred + K * y;
x_est(1:4) = x_est(1:4) / norm(x_est(1:4));

% Limit angular velocity
max_w = hardware.rw.max_speed / 100;
for i = 5:7
    if abs(x_est(i)) > max_w
        x_est(i) = sign(x_est(i)) * max_w;
    end
end

% Covariance update
P = (eye(7) - K * H) * P_pred;
P = 0.5 * (P + P');
min_eig = min(eig(P));
if min_eig < 1e-10
    P = P + (1e-10 - min_eig) * eye(7);
end

end

function R = quat2rotm_local(q)
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);
    R = [1-2*(q2^2+q3^2),   2*(q1*q2-q0*q3),   2*(q1*q3+q0*q2);
         2*(q1*q2+q0*q3),   1-2*(q1^2+q3^2),   2*(q2*q3-q0*q1);
         2*(q1*q3-q0*q2),   2*(q2*q3+q0*q1),   1-2*(q1^2+q2^2)];
end
