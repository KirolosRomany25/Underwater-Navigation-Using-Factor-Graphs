%% buildUnderwaterSensorData.m

% Build sensorData for the underwater factor graph so i can use the same
% code provided by matlab. 

% ALL measurements are expressed in the SAME local navigation frame
% (ENU assumed) with origin at [0 0 0]:
%
%   accelData : 50000 x 3   linear acceleration [m/s^2]        (100 Hz)
%   dvlData   :  5000 x 3   velocity [m/s]                     (10 Hz)
%   rangeData :   500 x 1   scalar range AUV <-> surface unit  (1 Hz)
%   gpsData   :   500 x 3   surface-unit position [m]          (1 Hz)
%
% Since everything is in the nav frame, the vehicle orientation is kept
% locked to identity in the graph; so body frame == nav
% frame and no rotations are needed anywhere.

 clc;
 close all; 
 clear all; 
 
%% ------------------------------------------------------------------
%  (A) LOAD  DATA
%      IMU   : 50000 x 3   nav-frame acceleration, 100 Hz
%      DVL   : 5000 x 3    nav-frame velocity, 10 Hz
%      GPS   : 500 x 3     surface-unit position [m], 1 Hz
%      Range : 500 x 1     scalar range, 1 Hz (delayed by 4 epochs)/ to be
%      set dinamically later based on the effective time delay 
% -------------------------------------------------------------------
T = 500;  % ho misure di 500 secondi. 

load("My_measurments_Final.mat","IMU","DVL","GPS","Range"); 

accelData = IMU;                            % 50000 x 3 -> 100 samples/epoch
dvlData   = DVL;                            % 5000 x 3  -> 10 samples/epoch
rangeData = Range;                          % 500 x 1   -> 1 sample/epoch
gpsData   = GPS;                            % 500 x 3   -> 1 sample/epoch
gpsData(:,3) = 0;                           % assumo z = 0 in modo che il surface è il mio ref. 


% factor imu vuole saper se l'accellerazione di gravità è già compensata o l
accelIncludesGravity = false;               % <-- set according to your sim


gInternal = 9.81 ;
fprintf("factorIMU internal gravity constant: %.6f m/s^2\n", gInternal);
gravityENU = [0 0 -gInternal];              

if ~accelIncludesGravity
    % raw reading = kinematic acceleration - gravity
    accelData = accelData - gravityENU;    
end

%% ------------------------------------------------------------------
%  (B) RATES DERIVED FROM COUNTS
% -------------------------------------------------------------------
numEpochs = numel(rangeData);               % 500 epochs at 1 Hz
imuFs = size(accelData,1)/T;                % 100 Hz
nA    = size(accelData,1)/numEpochs;        % 100 accel samples per epoch
nD    = size(dvlData,1)/numEpochs;          % 10 DVL samples per epoch

assert(mod(size(accelData,1),numEpochs)==0 && mod(size(dvlData,1),numEpochs)==0, ...
    "Sample counts must be integer multiples of the number of epochs.");

%% ------------------------------------------------------------------
%  (C) PARAMETERS
% -------------------------------------------------------------------

imuNoise.AccelerometerNoise     = 0.1  * eye(3);   % sigma ~ 0.1 m/s^2 from data
imuNoise.AccelerometerBiasNoise = 1e-10 * eye(3);  % 
% Gyro is ABSENT: zero readings + huge noise => rotation constraint off

imuNoise.GyroscopeNoise         = 1e-8  * eye(3);
imuNoise.GyroscopeBiasNoise     = 1e-4 * eye(3);

sensorSigmas.Range = 0.01;                   % [m]
sensorSigmas.DVL   = [0.001 0.001 0.001];      % [m/s] estimated from data scatter

numEpochsPerOptim = 1;                     % optimize every 10 s

initPos    = [0 0 20];                      % TRUE initial position, INCLUDING
                                            % depth (use -20 if your frame has
                                            % z pointing up). A wrong initial z
                                            % makes the range LOS degenerate.
initOrient = quaternion(1,0,0,0);           % identity, locked in the graph

%% ------------------------------------------------------------------
%  (D) SLICE INTO 1 Hz EPOCHS BY BLOCK INDEXING
% -------------------------------------------------------------------
sensorData = cell(1, numEpochs);
for k = 1:numEpochs
    s.AccelReadings  = accelData((k-1)*nA+1 : k*nA, :);   % 100 x 3
    s.GyroReadings   = zeros(nA,3);                       % NO gyro
    s.NumIMUReadings = nA;

    s.DVLReadings  = dvlData((k-1)*nD+1 : k*nD, :);       % 10 x 3, nav frame
    s.RangeReading = rangeData(k);                        % scalar [m]
    s.BeaconPosNav = gpsData(k,:);                        % 1 x 3 [m], already
                                                          % in the local frame
    sensorData{k} = s;
end

numIMUSamplesPerEpoch = nA * ones(numEpochs,1);

save("underwaterSensorData.mat","sensorData","imuFs","imuNoise", ...
     "sensorSigmas","numEpochsPerOptim","initPos","initOrient", ...
     "numIMUSamplesPerEpoch");

fprintf("Saved %d epochs: %d accel + %d DVL samples each (imuFs = %g Hz).\n", ...
        numEpochs, nA, nD, imuFs);

figure;
plot3(gpsData(:,1),gpsData(:,2),gpsData(:,3));
grid on;

%% Accelerazioni IMU
figure;

subplot(3,1,1);
plot(IMU(:,1), 'LineWidth', 1.2);
grid on;
title('Accelerazione X');
ylabel('a_x');

subplot(3,1,2);
plot(IMU(:,2), 'LineWidth', 1.2);
grid on;
title('Accelerazione Y');
ylabel('a_y');

subplot(3,1,3);
plot(IMU(:,3), 'LineWidth', 1.2);
grid on;
title('Accelerazione Z');
ylabel('a_z');
xlabel('Campione');

%% Velocità DVL
figure;

subplot(3,1,1);
plot(dvlData(:,1), 'LineWidth', 1.2);
grid on;
title('Velocità X');
ylabel('v_x');

subplot(3,1,2);
plot(dvlData(:,2), 'LineWidth', 1.2);
grid on;
title('Velocità Y');
ylabel('v_y');

subplot(3,1,3);
plot(dvlData(:,3), 'LineWidth', 1.2);
grid on;
title('Velocità Z');
ylabel('v_z');
xlabel('Campione');

figure;
plot(rangeData);