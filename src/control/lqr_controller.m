function [torque_cmd, K] = lqr_controller(x_current, x_desired)

q = x_current(1:4);
w = x_current(5:7);
q_des = x_desired(1:4);
w_des = x_desired(5:7);

% Error quaternion: q_err = q_des* ⊗ q (rotation from desired to current)
q_err = [q_des(1)*q(1) + q_des(2:4)'*q(2:4);
         q_des(1)*q(2:4) - q(1)*q_des(2:4) + cross(q(2:4), q_des(2:4))];
if q_err(1) < 0, q_err = -q_err; end
theta_err = 2*q_err(2:4);
w_err = w - w_des;

% State error
x_err = [theta_err; w_err];

global I
J = I;
invJ = inv(J);

% Linearized system: theta_ddot = invJ * tau
A = [zeros(3), eye(3); zeros(3), zeros(3)];
B = [zeros(3); invJ];

% LQR weights
Q = diag([1, 1, 1, 0.1, 0.1, 0.1]);
R = eye(3) * 10;

K = lqr(A, B, Q, R);

% Control law
torque_cmd = -K * x_err;

% Saturation
maxT = 0.002;
torque_cmd = max(min(torque_cmd, maxT), -maxT);

end
