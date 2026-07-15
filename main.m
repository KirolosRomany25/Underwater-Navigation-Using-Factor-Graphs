clear; 
clc; 
close all;
load("underwaterSensorData.mat");

%%
Gt = factorGraph;

addFactor(Gt, factorPoseSE3Prior(1, Measurement=[5 0 0 1 0 0 0], ...
    Information=diag([1e6 1e6 1e6 1e-9 1e-9 1e-9])));
nodeState(Gt,1,[0 0 0 0.7071 0.7071 0 0]);
optimize(Gt,factorGraphSolverOptions);
s = nodeState(Gt,1);
if abs(s(1)-5) < 0.5
    % First diagonal block acts on POSITION -> ordering is [pos|rot]
    infoAttOnly = diag([1e-9 1e-9 1e-9 1e6 1e6 1e6]);
    fprintf("Information ordering detected: [position | rotation]\n");
else
    % First diagonal block acts on ROTATION -> ordering is [rot|pos]
    infoAttOnly = diag([1e6 1e6 1e6 1e-9 1e-9 1e-9]);
    fprintf("Information ordering detected: [rotation | position]\n");
end
clear Gt s

%% ---------------- Node bookkeeping ------------------------------------

numNodesPerTimeStep = 3;                       % [POSE_SE3, VEL3, IMU_BIAS]
currNodeIDs = [1 2 3 4 5 6];                   % [poseT0 velT0 biasT0 poseT1 velT1 biasT1]

t0IndexPose = 1;  t1IndexPose = t0IndexPose + numNodesPerTimeStep;
t0IndexVel  = 2;  t1IndexVel  = t0IndexVel  + numNodesPerTimeStep;
t0IndexBias = 3;  t1IndexBias = t0IndexBias + numNodesPerTimeStep;

beaconBaseID = 1e6;                            % one POINT_XYZ node per epoch

%% ---------------- Graph and priors ------------------------------------
G = factorGraph;
qI       = [1 0 0 0];                          % identity quaternion
prevPose = [initPos qI];
prevVel  = [0 0 0];
prevBias = [0 0 0 0 0 0];


% Initial pose prior
addFactor(G, factorPoseSE3Prior(currNodeIDs(t0IndexPose), ...
    Measurement=prevPose, Information=1e6*eye(6)));

addFactor(G, factorVelocity3Prior(currNodeIDs(t0IndexVel), ...
    Measurement=prevVel, Information=100*eye(3)));


addFactor(G, factorIMUBiasPrior(currNodeIDs(t0IndexBias), ...
    Measurement=prevBias, Information=diag([1e6 1e6 1e6 1 1 1])));

nodeState(G,currNodeIDs(t0IndexPose),prevPose);
nodeState(G,currNodeIDs(t0IndexVel),prevVel);
nodeState(G,currNodeIDs(t0IndexBias),prevBias);

infoDVL = diag(1./sensorSigmas.DVL.^2);

opts    = factorGraphSolverOptions(MaxIterations=100);

% Acoustic latency: the range received at epoch k is the geometric
% distance at epoch k - rangeDelayEpochs. In a factor graph this is
% handled EXACTLY: the factor is simply
% attached to the past pose node, which still lives in the graph.
rangeDelayEpochs = 4;                          % 4 s at 1 Hz

numEpochs = numel(sensorData);
poseIDs   = zeros(1,numEpochs);

%% ---------------- Main loop -------------------------------------------
for ii = 1:numEpochs
    poseIDs(ii) = currNodeIDs(t0IndexPose);

    % --- 1. Preintegrated acceleration factor (zero gyro, huge gyro noise)
    fIMU = factorIMU(currNodeIDs, imuFs, ...
        imuNoise.GyroscopeBiasNoise, imuNoise.AccelerometerBiasNoise, ...
        imuNoise.GyroscopeNoise,     imuNoise.AccelerometerNoise, ...
        sensorData{ii}.GyroReadings, sensorData{ii}.AccelReadings);
    addFactor(G,fIMU);

    % --- 2. DELAYED range-only pseudo-measurement -----------------------
    % The range received now (epoch ii) is the geometric distance at epoch
    % iiMeas = ii - rangeDelayEpochs. Attach the factor to THAT pose node,
    % using the buoy position at THAT epoch.

    iiMeas = ii - rangeDelayEpochs;
    if iiMeas >= 1
        pB    = sensorData{iiMeas}.BeaconPosNav(:);  % buoy position at t(k-4)
        pPast = nodeState(G, poseIDs(iiMeas));       % vehicle estimate at t(k-4)
        dNav  = pB - pPast(1:3).';

        % Protection: if the estimated vehicle-buoy distance is too small the
        % line-of-sight direction is unreliable -> skip this measurement.

        if norm(dNav) > 1.0
            u = dNav / norm(dNav);                   % unit LOS at t(k-4)

            mBody     = (sensorData{ii}.RangeReading * u).';
            infoRange = (u*u.')/sensorSigmas.Range^2 + 1e-6*eye(3);
            %infoRange = eye(3);

            beaconID = beaconBaseID + iiMeas;
            addFactor(G, factorPoseSE3AndPointXYZ([poseIDs(iiMeas) beaconID], ...
                Measurement=mBody, Information=infoRange));
            nodeState(G,beaconID,pB.');              % known position
            fixNode(G,beaconID);                     % not estimated
        end
    end


    % --- 3. Initial guess for t1 nodes from IMU prediction
    [predictedPose,predictedVel] = predict(fIMU,prevPose,prevVel,prevBias);
    nodeState(G,currNodeIDs(t1IndexPose),predictedPose);
    nodeState(G,currNodeIDs(t1IndexVel),predictedVel);
    nodeState(G,currNodeIDs(t1IndexBias),prevBias);

    % --- 4. Lock the orientation of the new pose node to identity
    %        (attitude-only prior, built with the auto-detected ordering)
    addFactor(G, factorPoseSE3Prior(currNodeIDs(t1IndexPose), ...
        Measurement=[0 0 0 qI], Information=infoAttOnly));

    % --- 5. DVL: nav-frame velocity prior on the t1 node.

    nLast = min(3, size(sensorData{ii}.DVLReadings,1));
    vNav  = mean(sensorData{ii}.DVLReadings(end-nLast+1:end,:), 1);
    addFactor(G, factorVelocity3Prior(currNodeIDs(t1IndexVel), ...
        Measurement=vNav, Information=infoDVL));
    
    

    % --- 6. Optimize periodically
    if (mod(ii,numEpochsPerOptim) == 0) || (ii == numEpochs)
        fprintf("Epoch %d range = %.3f\n", ii, sensorData{ii}.RangeReading);
        p = nodeState(G,currNodeIDs(t1IndexPose));
        fprintf("Epoch %d BEFORE: z = %.3f\n", ii, p(3));
        solnInfo = optimize(G,opts); 
        p = nodeState(G,currNodeIDs(t1IndexPose));
        fprintf("Epoch %d AFTER : z = %.3f\n", ii, p(3));

    end

    % --- 7. Advance one time step
    prevPose = nodeState(G,currNodeIDs(t1IndexPose));
    prevVel  = nodeState(G,currNodeIDs(t1IndexVel));
    prevBias = nodeState(G,currNodeIDs(t1IndexBias));
    currNodeIDs = currNodeIDs + numNodesPerTimeStep;
end

%% ---------------- Extract estimated trajectory ------------------------
estPos = zeros(numEpochs,3);
for ii = 1:numEpochs
    p = nodeState(G,poseIDs(ii));
    estPos(ii,:) = p(1:3);
end

figure; plot3(estPos(:,1),estPos(:,2),estPos(:,3),'b.-'); hold on; grid on;
zlim([0 30]); xlabel('x [m]'); ylabel('y [m]'); zlabel('z [m]'); hold off;
title('Underwater FG trajectory (range + DVL + accel)');

t = 1:500; 

figure;
plot(t, estPos(:,1), 'r.');
grid on;
xlabel('t [s]');
ylabel('x [m]');
title('Underwater FG trajectory (X direction)');

figure;
plot(t, estPos(:,2), 'r.');
grid on;
xlabel('t [s]');
ylabel('y [m]');
title('Underwater FG trajectory (Y direction)');

figure;
plot(t, estPos(:,3), 'r.');
grid on;
xlabel('t [s]');
ylabel('z [m]');
title('Underwater FG trajectory (Z direction)');



%Just prepared for the ground truth when i add it so i can compute the RMS
% With ground truth gtPos (numEpochs x 3):
% posDiff = estPos - gtPos;
% posRMS  = sqrt(mean(posDiff.^2));
% fprintf("3D Position RMS: X: %.2f, Y: %.2f, Z: %.2f (m)\n",posRMS);