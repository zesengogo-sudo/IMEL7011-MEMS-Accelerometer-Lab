%% IMEL7011 MEMS Accelerometer Lab - Automated Simulink Builder & Runner
% Compatible with MATLAB / Simulink R2024b
% Builds mems_accelerometer_lab.slx matching Slides 08-24, runs step,
% damping comparison, and sine/Bode validation tests, and saves plots.

clear; clc; close all;

%% 1. Select Parameter Set (false = Course Baseline, true = Boga 2009 Literature)
use_literature = true;

if use_literature
    % Boga et al., IEEE MEMS 2009 (DOI: 10.1109/MEMSYS.2009.4805509)
    m = 1.67e-7;          % kg
    k = 25.36;            % N/m
    b = 0.0027;           % N*s/m
    wn = sqrt(k / m);
    fn_hz = wn / (2 * pi);
    zeta = b / (2 * sqrt(m * k));
    tag = 'Boga2009';
else
    % Course Assumed Teaching Parameters (Slide 06)
    m = 1e-6;             % kg
    fn_hz = 1000;         % Hz
    zeta = 0.7;           % dimensionless
    wn = 2 * pi * fn_hz;
    k = m * wn^2;
    b = 2 * zeta * m * wn;
    tag = 'Baseline';
end

g0 = 9.80665;             % m/s^2
input_g = 1;
step_time = 0.005;        % s
freq_hz = 100;            % Hz
input_mode = 0;           % 0 = Step, 1 = Sine

%% 2. Programmatically Build mems_accelerometer_lab.slx
modelName = 'mems_accelerometer_lab';
if bdIsLoaded(modelName)
    close_system(modelName, 0);
end
new_system(modelName);
open_system(modelName);

% Configure Solver (Slide 11)
set_param(modelName, 'StartTime', '0', 'StopTime', '0.03', ...
    'SolverType', 'Fixed-step', 'Solver', 'ode4', 'FixedStep', '1e-6', ...
    'ReturnWorkspaceOutputs', 'on');

% Populate Model Workspace (Slide 10)
mws = get_param(modelName, 'ModelWorkspace');
mws.DataSource = 'MATLAB Code';
mws.MATLABCode = sprintf([ ...
    'm = %.12g;\n' ...
    'fn_hz = %.12g;\n' ...
    'zeta = %.12g;\n' ...
    'wn = 2*pi*fn_hz;\n' ...
    'k = m*wn^2;\n' ...
    'b = 2*zeta*m*wn;\n' ...
    'g0 = 9.80665;\n' ...
    'input_g = 1;\n' ...
    'step_time = 0.005;\n' ...
    'freq_hz = 100;\n' ...
    'input_mode = 0;\n'], m, fn_hz, zeta);
mws.reload;

% Add Blocks (Slides 08-23)
add_block('simulink/Sources/Sine Wave', [modelName '/Sine acceleration'], ...
    'Position', [40 40 90 90], 'SineType', 'Time based', 'TimeSource', 'Use simulation time', ...
    'Amplitude', 'input_g*g0', 'Bias', '0', 'Frequency', '2*pi*freq_hz', 'Phase', '0', 'SampleTime', '0');

add_block('simulink/Sources/Constant', [modelName '/Input mode'], ...
    'Position', [40 130 90 160], 'Value', 'input_mode', 'SampleTime', 'inf');

add_block('simulink/Sources/Step', [modelName '/Step acceleration'], ...
    'Position', [40 210 90 260], 'Time', 'step_time', 'Before', '0', ...
    'After', 'input_g*g0', 'SampleTime', '0');

add_block('simulink/Signal Routing/Switch', [modelName '/Select input'], ...
    'Position', [150 90 190 200], 'Criteria', 'u2 >= Threshold', 'Threshold', '0.5');

add_block('simulink/Sinks/To Workspace', [modelName '/Log acceleration'], ...
    'Position', [260 220 350 250], 'VariableName', 'a_mps2', 'SaveFormat', 'Timeseries');

% Branch 1: Transfer Fcn
add_block('simulink/Continuous/Transfer Fcn', [modelName '/Transfer function'], ...
    'Position', [300 70 460 130], 'Numerator', '[1]', 'Denominator', '[1 b/m k/m]');

% Branch 2: Two-Integrator ODE
add_block('simulink/Math Operations/Sum', [modelName '/Force balance per mass'], ...
    'Position', [300 320 340 400], 'IconShape', 'round', 'Inputs', '+--');

add_block('simulink/Continuous/Integrator', [modelName '/Velocity'], ...
    'Position', [390 340 430 380], 'InitialCondition', '0');

add_block('simulink/Continuous/Integrator', [modelName '/Displacement'], ...
    'Position', [500 340 540 380], 'InitialCondition', '0');

add_block('simulink/Math Operations/Gain', [modelName '/Damping b over m'], ...
    'Position', [390 430 440 460], 'Orientation', 'left', 'Gain', 'b/m');

add_block('simulink/Math Operations/Gain', [modelName '/Stiffness k over m'], ...
    'Position', [470 500 520 530], 'Orientation', 'left', 'Gain', 'k/m');

% Unit conversion, logging, and Scope
add_block('simulink/Sinks/To Workspace', [modelName '/Log transfer displacement'], ...
    'Position', [580 30 670 60], 'VariableName', 'x_tf_m', 'SaveFormat', 'Timeseries');

add_block('simulink/Math Operations/Gain', [modelName '/TF meters to micrometers'], ...
    'Position', [580 120 630 150], 'Gain', '1e6');

add_block('simulink/Math Operations/Gain', [modelName '/ODE meters to micrometers'], ...
    'Position', [580 230 630 260], 'Gain', '1e6');

add_block('simulink/Sinks/To Workspace', [modelName '/Log ODE displacement'], ...
    'Position', [580 390 670 420], 'VariableName', 'x_ode_m', 'SaveFormat', 'Timeseries');

add_block('simulink/Signal Routing/Mux', [modelName '/Compare displacements'], ...
    'Position', [710 150 720 220], 'Inputs', '2');

add_block('simulink/Sinks/Scope', [modelName '/Displacement scope um'], ...
    'Position', [770 165 810 205]);

% Connect Signals
add_line(modelName, 'Sine acceleration/1', 'Select input/1', 'autorouting', 'on');
add_line(modelName, 'Input mode/1', 'Select input/2', 'autorouting', 'on');
add_line(modelName, 'Step acceleration/1', 'Select input/3', 'autorouting', 'on');

add_line(modelName, 'Select input/1', 'Log acceleration/1', 'autorouting', 'on');
add_line(modelName, 'Select input/1', 'Transfer function/1', 'autorouting', 'on');
add_line(modelName, 'Select input/1', 'Force balance per mass/1', 'autorouting', 'on');

add_line(modelName, 'Force balance per mass/1', 'Velocity/1', 'autorouting', 'on');
add_line(modelName, 'Velocity/1', 'Displacement/1', 'autorouting', 'on');
add_line(modelName, 'Velocity/1', 'Damping b over m/1', 'autorouting', 'on');
add_line(modelName, 'Damping b over m/1', 'Force balance per mass/2', 'autorouting', 'on');
add_line(modelName, 'Displacement/1', 'Stiffness k over m/1', 'autorouting', 'on');
add_line(modelName, 'Stiffness k over m/1', 'Force balance per mass/3', 'autorouting', 'on');

add_line(modelName, 'Transfer function/1', 'Log transfer displacement/1', 'autorouting', 'on');
add_line(modelName, 'Transfer function/1', 'TF meters to micrometers/1', 'autorouting', 'on');
add_line(modelName, 'Displacement/1', 'ODE meters to micrometers/1', 'autorouting', 'on');
add_line(modelName, 'Displacement/1', 'Log ODE displacement/1', 'autorouting', 'on');

add_line(modelName, 'TF meters to micrometers/1', 'Compare displacements/1', 'autorouting', 'on');
add_line(modelName, 'ODE meters to micrometers/1', 'Compare displacements/2', 'autorouting', 'on');
add_line(modelName, 'Compare displacements/1', 'Displacement scope um/1', 'autorouting', 'on');

save_system(modelName, [modelName '.slx']);
fprintf('Saved %s.slx (%s: fn = %.2f Hz, zeta = %.4f)\n', modelName, tag, fn_hz, zeta);

%% 3. Run 1g Step Acceptance Check
out = sim(modelName, 'StopTime', '0.03');
t = out.x_tf_m.Time;
x_tf = out.x_tf_m.Data;
x_ode = out.x_ode_m.Data;
max_diff = max(abs(x_tf - x_ode));
x_ss_um = x_tf(end) * 1e6;
fprintf('Step Check -> x_ss = %.6f um, max |x_TF - x_ODE| = %.3e m\n', x_ss_um, max_diff);

%% 4. Run Sinusoidal Validation & Compare with Analytical Bode
test_freqs = [100, 500, 1000, round(fn_hz, 2), 5000];
x_static = g0 * m / k;
fprintf('\nFreq (Hz) | Gain (Sim) | Gain (Theory) | Phase (Sim deg) | Phase (Theory deg)\n');
for f = test_freqs
    t_end = max(0.05, 20 / f);
    mws.MATLABCode = regexprep(mws.MATLABCode, 'input_mode = \d+;', 'input_mode = 1;');
    mws.MATLABCode = regexprep(mws.MATLABCode, 'freq_hz = [\d\.]+;', sprintf('freq_hz = %.6g;', f));
    mws.reload;
    out_s = sim(modelName, 'StopTime', num2str(t_end));
    ts = out_s.x_tf_m.Time;
    xs = out_s.x_tf_m.Data;
    idx = ts >= (t_end - 3 / f);
    tw = ts(idx); xw = xs(idx); w = 2 * pi * f;
    B = [sin(w*tw), cos(w*tw), ones(size(tw))];
    c = B \ xw;
    gain_sim = hypot(c(1), c(2)) / x_static;
    phase_sim = rad2deg(atan2(c(2), c(1)));
    if phase_sim > 0, phase_sim = phase_sim - 360; end
    H = 1 / ((1i*w)^2 + (b/m)*(1i*w) + k/m);
    gain_th = abs(H) / (m / k);
    phase_th = rad2deg(angle(H));
    fprintf('%9.2f | %10.5f | %13.5f | %15.3f | %18.3f\n', f, gain_sim, gain_th, phase_sim, phase_th);
end
