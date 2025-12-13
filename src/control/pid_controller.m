function [torque_cmd, gains] = pid_controller(x_current, x_desired)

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

global I
J = I;

% Gains: wn=0.5, zeta=0.7
wn = 0.5;
zeta = 0.7;
Kp = wn^2 * J;
Kd = 2*zeta*wn * J;
Ki = 1e-5 * J;

gains = struct('Kp', Kp, 'Kd', Kd, 'Ki', Ki);

% Integral state
persistent int_err
if isempty(int_err), int_err = zeros(3,1); end

% PID law (before saturation)
torque_raw = -Kp*theta_err - Kd*w_err - Ki*int_err;

% Saturation
maxT = 0.002;
torque_cmd = max(min(torque_raw, maxT), -maxT);

% Anti-windup
dt = 0.1;
Tt = 1/wn;
sat_err = Ki \ (torque_cmd - torque_raw);
int_err = int_err + dt*(theta_err + (1/Tt)*sat_err);

end
