# CubeSat ADCS Simulator

3U CubeSat attitude control simulation in MATLAB. Compares PID vs LQR with EKF state estimation.

## Structure

```
config/adcs_hardware_config.m   - spacecraft and sensor parameters
src/control/pid_controller.m    - PID with anti-windup
src/control/lqr_controller.m    - LQR
src/estimation/ekf_with_hardware.m - 7-state EKF
test_pid_with_ekf.m             - PID simulation
test_lqr_with_ekf.m             - LQR simulation
controller_analysis.m          - frequency response plots
```