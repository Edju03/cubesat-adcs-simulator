% ADCS Hardware Configuration
% All parameters for dynamics, EKF, PID, and LQR controllers

% Earth
R = 6.371e6;          % Earth radius [m]
M = 5.972e24;         % Earth mass [kg]
G = 6.67e-11;         % Gravitational constant
mu = G*M;             % Gravitational parameter

% 3U CubeSat body
ms = 5.031 - 3*0.185; % Spacecraft mass without wheels [kg]
lx = 0.1;             % Length x [m]
ly = 0.1;             % Length y [m]
lz = 0.3;             % Length z [m]
l = [lx; ly; lz];
lsort = sort(l);
Amax = lsort(2)*lsort(3);  % Max cross-sectional area [m^2]
lmax = l(3);               % Max length [m]
CD = 1.0;                  % Drag coefficient

% Spacecraft inertia (body only, without wheels)
Is = (ms/12) * diag([ly^2+lz^2, lx^2+lz^2, lx^2+ly^2]);

% Reaction Wheels (Sinclair RW-0.03)
mr = 0.185;                    % Wheel mass [kg]
rr = 0.042;                    % Wheel radius [m]
hr = 0.019;                    % Wheel height [m]
maxSpeed = 8000 * 2*pi/60;     % Max wheel speed [rad/s]
maxTorque = 0.002;             % Max torque [N-m]

% Wheel spin axis orientations (body frame)
n1 = [0; 1; 0];
n2 = [1; 1; 1] / norm([1; 1; 1]);
n3 = [1; 0; 0];

% Wheel positions from spacecraft CG [m]
r1 = [0.004; 0; 0];
r2 = [0; 0.004; 0];
r3 = [0; 0; 0.004];

% Wheel inertia tensor (wheel frame)
Idisk = (1/12) * (3*rr^2 + hr^2);
IrR = mr * diag([0.5*rr^2, Idisk, Idisk]);
maxAlpha = maxTorque / IrR(1,1);  % Max angular acceleration

% Transform wheel inertia to body frame
T1 = Rscrew(n1);
T2 = Rscrew(n2);
T3 = Rscrew(n3);
Ir1B = T1' * IrR * T1;
Ir2B = T2' * IrR * T2;
Ir3B = T3' * IrR * T3;

% Control allocation matrix (torque to wheel accelerations)
J = [Ir1B*n1, Ir2B*n2, Ir3B*n3];
Jinv = J' * inv(J*J');

% Wheel inertia at spacecraft CG (parallel axis theorem)
sr1 = skew(r1);
sr2 = skew(r2);
sr3 = skew(r3);
Ir1Bcg = Ir1B + mr * (sr1' * sr1);
Ir2Bcg = Ir2B + mr * (sr2' * sr2);
Ir3Bcg = Ir3B + mr * (sr3' * sr3);

% Total spacecraft mass and inertia
m = ms + 3*mr;
I = Is + Ir1Bcg + Ir2Bcg + Ir3Bcg;
invI = inv(I);

% Magnetorquer (not used for PID/LQR, current=0)
n_magtorquer = 84;      % Number of turns
A_magtorquer = 0.02;    % Coil area [m^2]
maxCurrent = 120;       % Max current [mA]

% Sensor parameters
dt = 0.1;               % Timestep [s]
fsensor = 1;            % Sensor frequency factor
nextSensorUpdate = 1.0; % Sensor update interval [s]

% Sensor biases (random at startup)
MagscaleBias = (4e-7) * fsensor;
MagFieldBias = MagscaleBias * (2*rand() - 1);
AngscaleBias = 0.01 * fsensor;
AngFieldBias = AngscaleBias * (2*rand() - 1);
EulerBias = (2*pi/180) * fsensor * (2*rand() - 1);

% Star Tracker (Arcsec Sagitta)
star.accuracy_cross = 2 * (pi/180) / 3600;   % Cross-axis accuracy [rad]
star.accuracy_roll = 10 * (pi/180) / 3600;   % Roll accuracy [rad]

% Magnetometer
mag.sigma = 500e-9;     % Noise std [T]

% IMU Gyroscope (Bosch BMI088)
imu.gyro.noise_density = 0.014 * (pi/180);           % [rad/s/sqrt(Hz)]
imu.gyro.bias_stability = 2 * (pi/180) / 3600;       % [rad/s]

% Reaction wheel struct (for EKF)
rw.inertia = IrR;
rw.torque_max = maxTorque;
rw.max_speed = maxSpeed;

% Spacecraft struct (for EKF)
spacecraft.inertia = I;
spacecraft.mass = m;

% EKF Measurement Noise (R matrix)
imu.gyro.sigma_discrete = imu.gyro.noise_density / sqrt(dt);
imu.gyro.R = imu.gyro.sigma_discrete^2 * eye(3);
mag.R = mag.sigma^2 * eye(3);
sigma_q_cross = star.accuracy_cross / 2;
sigma_q_roll = star.accuracy_roll / 2;
sigma_q0 = sigma_q_cross / 10;
star.R = diag([sigma_q0^2, sigma_q_cross^2, sigma_q_cross^2, sigma_q_roll^2]);
R_ekf = blkdiag(mag.R, star.R);

% Disturbance torques (for simulation)
disturbances.total_rms = sqrt((1e-6)^2 + (5e-7)^2 + (2e-7)^2 + (5e-6)^2);

% EKF Process Noise (Q matrix)
dist_total_rms = disturbances.total_rms;
angular_accel_uncertainty = dist_total_rms / I(1,1);
Q_quat = 1e-16 * eye(4);
q_omega_rate = 5 * angular_accel_uncertainty;
Q_omega = (q_omega_rate * dt)^2 * eye(3);
q_bias_rate = imu.gyro.bias_stability * sqrt(dt);
Q_bias = q_bias_rate^2 * eye(3);
Q_ekf = blkdiag(Q_quat, Q_omega, Q_bias);
Q_ekf_simple = blkdiag(Q_quat, Q_omega);
