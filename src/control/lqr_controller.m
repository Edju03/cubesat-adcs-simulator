function [torque_cmd, K] = lqr_controller(x_current, x_desired)
% LQR attitude controller

q = x_current(1:4);
w = x_current(5:7);
q_des = x_desired(1:4);
w_des = x_desired(5:7);

% Quaternion error
q_err = [q_des(1)*q(1) + q_des(2:4)'*q(2:4);
         q_des(1)*q(2:4) - q(1)*q_des(2:4) + cross(q(2:4), q_des(2:4))];
if q_err(1) < 0, q_err = -q_err; end
theta_err = 2*q_err(2:4);
w_err = w - w_des;

x_err = [theta_err; w_err];

global I
J = I;
invJ = inv(J);

% State-space model
A = [zeros(3), eye(3); zeros(3), zeros(3)];
B = [zeros(3); invJ];

% LQR weights
Q = diag([1, 1, 1, 0.1, 0.1, 0.1]);
R = eye(3) * 10;

K = lqr(A, B, Q, R);

torque_cmd = -K * x_err;

maxT = 0.002;
torque_cmd = max(min(torque_cmd, maxT), -maxT);

end
