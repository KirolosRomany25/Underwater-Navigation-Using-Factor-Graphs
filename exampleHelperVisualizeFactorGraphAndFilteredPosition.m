classdef exampleHelperVisualizeFactorGraphAndFilteredPosition < handle
%EXAMPLEHELPERVISUALIZEFACTORGRAPHANDFILTEREDPOSITION Plot factor graph and
%   logged filtered position estimates.
%   
%   This class is for internal use only. It may be removed in the future.

%   Copyright 2021-2022 The MathWorks, Inc.

    properties (Access = private)
        GeoPlotLines
    end

    methods
        function obj = exampleHelperVisualizeFactorGraphAndFilteredPosition
            geoPlotLines = geoplot(NaN, NaN, NaN, NaN, LineWidth=1.5);
            geobasemap satellite
            legend("Factor graph", "On-board filter")
            obj.GeoPlotLines = geoPlotLines;
        end

        function updatePlot(obj, ii, G, poseIDs, posLLA, lla0, numIMUPerGPS)
            geoPlotLines = obj.GeoPlotLines;
            P = zeros(ii,7);
            for jj = 1:ii
                P(jj,:) = nodeState(G, poseIDs(jj));
            end
            P = P(2:end,:);
            estPos = P(:,1:3);

            estPosLLA = enu2lla(estPos, lla0, "ellipsoid");
            colors = colororder;
            set(geoPlotLines(1), LatitudeData=estPosLLA(:,1), ...
                LongitudeData=estPosLLA(:,2), Color=colors(3,:));
            imuSamplesPerGPS = numIMUPerGPS(1:ii);
            filteredPosIdx = 1:sum(imuSamplesPerGPS(:));
            set(geoPlotLines(2), LatitudeData=posLLA(filteredPosIdx,1), ...
                LongitudeData=posLLA(filteredPosIdx,2), Color=colors(2,:));
        end
    end

end