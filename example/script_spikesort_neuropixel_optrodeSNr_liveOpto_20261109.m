%% Spike detection
% pause(25*60);

clear, clc
folders = { ...
    % 'C:\SERVER\daisy38\daisy38_20261110', ... SNr somBiPOLES Optrode, NEW OPTO channels, unilateral (optrode only, right) stim, forgot to move mirror to other fiber; first session with od.OptoLog
    % 'C:\SERVER\daisy38\daisy38_20261111', ... SNr somBiPOLES Optrode, NEW OPTO channels, stopped at channel 290; weired results over 2GB/channel spikes
    % 'C:\SERVER\daisy38\daisy38_20261120', ... SNr somBiPOLES Optrode, NEW OPTO channels, autosorted; s[ecial session just to test if unilateral vs. bilateral stim causes rotations -> optrode side causes CW or CCW rotation in mouse with blue or orange light
    % 'C:\SERVER\daisy38\daisy38_20261105', ... SNr somBiPOLES Optrode, OLD OPTO channels, Sorting on Neuropixel (doing onionpeeling for 129:384; 1:128 manually all done; super slow about 500+s per channel)
    'C:\SERVER\daisy38\daisy38_20261026', ... SNr somBiPOLES Optrode, OLD OPTO channels, DONE
    'C:\SERVER\daisy38\daisy38_20261027', ... SNr somBiPOLES Optrode, OLD OPTO channels, DONE
    'C:\SERVER\daisy38\daisy38_20261028', ... SNr somBiPOLES Optrode, OLD OPTO channels, DONE
    'C:\SERVER\daisy38\daisy38_20261119', ... SNr somBiPOLES Optrode, NEW OPTO channels, DONE
    'C:\SERVER\daisy39\daisy39_20261112', ... SNr somBiPOLES Optrode, NEW OPTO channels, DONE, few high-firing units
    'C:\SERVER\daisy39\daisy39_20261113', ... SNr somBiPOLES Optrode, NEW OPTO channels, DONE
    'C:\SERVER\daisy39\daisy39_20261117', ... SNr somBiPOLES Optrode, NEW OPTO channels, DONE (Good neurons)
    'C:\SERVER\daisy39\daisy39_20261118', ... SNr somBiPOLES Optrode, NEW OPTO channels, DONE
    };

chunkSize = 32;
nChunks = 384/chunkSize;
assert(mod(chunkSize, 1) == 0)

for iSession = 1:length(folders)
    try
        tr = TetrodeRecording;
        tr.SelectFiles(NeuropixelPath=folders{iSession});
        if ~isfolder(fullfile(tr.Path.imec, 'Spikes'))
            fprintf('Reading file: %s\\%s...\n', tr.Path.imec, tr.Files.imec);
            tr.ReadFiles(Duration=60, NumSigmas=4, NumSigmasReturn=1.5, NumSigmasReject=10, WaveformWindow=[-0.5, 1], MaxMicroVolts=750, MinThresholdMicroVolts=15, MaxThresholdMicroVolts=250)
            tr.SaveNeuropixelIO();
        else
            fprintf('Spikes were previously detected in %s\\Spikes, not reading raw data again...\n', tr.Path.imec);
            tr.LoadNeuropixelIO();
        end

        % Read detected spikes and NIDQ digital/analog channels
        [~, sessionName] = fileparts(folders{iSession});
        sessionDate = strsplit(sessionName, '_'); sessionDate = sessionDate{end};
        if sessionDate < 20261110
            tr.ParseNeuropixelIO(DigitalChannels={'Sync', 0; 'Lick', 1; 'Press', 2; 'Reward', 3; 'Timeout', 4; 'Mot2Busy', 5; 'CueLeft', 6; 'CueRight', 7});
        else
            tr.ParseNeuropixelIO(DigitalChannels={'Sync', 0; 'Lick', 1; 'Press', 2; 'Reward', 3; 'Timeout', 4; 'UseLever', 5; 'LiveOpto1', 6; 'LiveOpto2', 7});
        end

        % Spike sort
        for iChunk = 1:nChunks
            tr.Spikes = [];
            channels = (1:chunkSize) + (iChunk-1)*chunkSize;
            tr.LoadSpikes(channels);
    
            tr.SpikeCullPhotoelectric(channels, 0.5e-3, DigitalEventNames=["StimOn", "StimOff"]);
            tr.IterativeArtifactRemoval(channels, MinSpikeRate=0.5, KIterative=4, KFinal=2, MaxIters=5, ...
                DimensionIterative=3, DimensionFinal=10, FeatureMethod='PCA', ClusterMethod='kmeans', ...
                WaveformWindow=[-0.5, 0.5]);
            tr.SaveSpikes(Channels=channels, Path='Spikes_AutoSortedIterative');
        end
    catch ME
        warning('Could not process folder: %s', folders{iSession})
        warning('Error in program %s.\nTraceback (most recent at top):\n%s\nError Message:\n%s', mfilename, getcallstack(ME), ME.message)
    end
end


%% Load sorted data on a different PC
clear, clc
folder = 'C:\SERVER\daisy38\daisy38_20261028';

tr = TetrodeRecording();
tr.SelectFiles(NeuropixelPath=folder)
tr.LoadNeuropixelIO();
[~, sessionName] = fileparts(folder);
sessionDate = strsplit(sessionName, '_'); sessionDate = sessionDate{end};
if datetime(sessionDate, Format='uuuuMMdd') < datetime('20261110', Format='uuuuMMdd')
    tr.ParseNeuropixelIO(DigitalChannels={'Sync', 0; 'Lick', 1; 'Press', 2; 'Reward', 3; 'Timeout', 4; 'Mot2Busy', 5; 'CueLeft', 6; 'CueRight', 7});
else
    tr.ParseNeuropixelIO(DigitalChannels={'Sync', 0; 'Lick', 1; 'Press', 2; 'Reward', 3; 'Timeout', 4; 'UseLever', 5; 'LiveOpto1', 6; 'LiveOpto2', 7});
end

channels = 1:128;
tr.LoadSpikes(channels, Path='Spikes_AutoSortedIterative');
tr.PlotAllChannels(Channels=channels, plotMethod='mean')

%%
tr.SaveSpikes(Channels=channels, Path='Spikes_Sorted')
channels = 129:256;
tr.Spikes = [];
tr.LoadSpikes(channels, Path='Spikes_AutoSortedIterative');
tr.PlotAllChannels(Channels=channels, plotMethod='mean')
%%
tr.SaveSpikes(Channels=channels, Path='Spikes_Sorted')
channels = 257:384;
tr.Spikes = [];
tr.LoadSpikes(channels, Path='Spikes_AutoSortedIterative');
tr.PlotAllChannels(Channels=channels, plotMethod='mean')
%%
tr.SaveSpikes(Channels=channels, Path='Spikes_Sorted')

%% Script to remove cluster1 from certain channels and recluster
channelsWithArtifacts = [257:302, 304:306, 308:336, 338:350, 352, 354, 356:2:362, 363:366, 368:370, 372:374, 376:2:382, 383:384];
for chn = channelsWithArtifacts
    tr.ClusterRemove(chn, 1);
end
tr.IterativeArtifactRemoval(channelsWithArtifacts, MinSpikeRate=0.5, KIterative=4, KFinal=2, MaxIters=5, ...
                DimensionIterative=3, DimensionFinal=10, FeatureMethod='PCA', ClusterMethod='kmeans', ...
                WaveformWindow=[-0.5, 0.5]);
clear chn

tr.PlotAllChannels(Channels=channels, plotMethod='mean')

%%
%% Convert to EphysUnits
folders = { ...
    % 'C:\SERVER\daisy38\daisy38_20261110', ... SNr somBiPOLES Optrode, NEW OPTO channels, unilateral (optrode only, right) stim, forgot to move mirror to other fiber; first session with od.OptoLog
    % 'C:\SERVER\daisy38\daisy38_20261111', ... SNr somBiPOLES Optrode, NEW OPTO channels, stopped at channel 290; weired results over 2GB/channel spikes
    % 'C:\SERVER\daisy38\daisy38_20261120', ... SNr somBiPOLES Optrode, NEW OPTO channels, autosorted; s[ecial session just to test if unilateral vs. bilateral stim causes rotations -> optrode side causes CW or CCW rotation in mouse with blue or orange light
    % 'C:\SERVER\daisy38\daisy38_20261105', ... SNr somBiPOLES Optrode, OLD OPTO channels, Sorting on Neuropixel (doing onionpeeling for 129:384; 1:128 manually all done; super slow about 500+s per channel)
    'C:\SERVER\daisy38\daisy38_20261026', ... SNr somBiPOLES Optrode, OLD OPTO channels, DONE
    'C:\SERVER\daisy38\daisy38_20261027', ... SNr somBiPOLES Optrode, OLD OPTO channels, DONE
    'C:\SERVER\daisy38\daisy38_20261028', ... SNr somBiPOLES Optrode, OLD OPTO channels, DONE
    'C:\SERVER\daisy38\daisy38_20261119', ... SNr somBiPOLES Optrode, NEW OPTO channels, DONE
    'C:\SERVER\daisy39\daisy39_20261112', ... SNr somBiPOLES Optrode, NEW OPTO channels, DONE, few high-firing units
    'C:\SERVER\daisy39\daisy39_20261113', ... SNr somBiPOLES Optrode, NEW OPTO channels, DONE
    'C:\SERVER\daisy39\daisy39_20261117', ... SNr somBiPOLES Optrode, NEW OPTO channels, DONE (Good neurons)
    'C:\SERVER\daisy39\daisy39_20261118', ... SNr somBiPOLES Optrode, NEW OPTO channels, DONE
    };

chunkSize = 32; % NumChannelsPerChunk
for iSession = 1:length(folders)
    try
        tr = TetrodeRecording();
        tr.SelectFiles(NeuropixelPath=folders{iSession});
        tr.LoadNeuropixelIO();
        % Read detected spikes and NIDQ digital/analog channels
        [~, sessionName] = fileparts(folders{iSession});
        sessionDate = strsplit(sessionName, '_'); sessionDate = sessionDate{end};
        if sessionDate < 20261110
            tr.ParseNeuropixelIO(DigitalChannels={'Sync', 0; 'Lick', 1; 'Press', 2; 'Reward', 3; 'Timeout', 4; 'Mot2Busy', 5; 'CueLeft', 6; 'CueRight', 7});
        else
            tr.ParseNeuropixelIO(DigitalChannels={'Sync', 0; 'Lick', 1; 'Press', 2; 'Reward', 3; 'Timeout', 4; 'UseLever', 5; 'LiveOpto1', 6; 'LiveOpto2', 7});
        end

        % IterativeArtifactRemoval (OnionPeeling): Load spikes
        for iChunk = 1:(384/chunkSize)
            channels = (iChunk-1)*chunkSize + 1 : iChunk*chunkSize;
            tr.LoadSpikes(channels, Path='Spikes_Sorted');

            if isempty(tr.Spikes) || isempty([tr.Spikes.Channel])
                tr.Spikes = [];
                continue
            end

            channels = [tr.Spikes.Channel];

            ar = AcuteRecording(tr, 'N/A');
            ar.binMoveResponse(tr, 'none', Window=[-1, 0], Store=true);
            eu = EphysUnit(ar, readWaveforms=false, cullITI=false, savepath='C:\SERVER\Units\SNr_BiPOLES', tr=tr);

            tr.Spikes = [];
            clear eu
        end
    catch ME
        warning('Could not process folder: %s', folders{iSession})
        warning('Error in program %s.\nTraceback (most recent at top):\n%s\nError Message:\n%s', mfilename, getcallstack(ME), ME.message)
    end
end

%%
clear
euAll = EphysUnit.load('C:\SERVER\Units\SNr_BiPOLES', waveforms=false, spikecounts=false, spikerates=false);
% Remove multiunits, fast (ISI test)
eu = euAll.removeMultiUnits(cullZeros=true);

% Remove drift, low spike rate units, fast
clear c
% Remove drift
c.isDrifting = detectDriftingUnits(eu, smoothWindow=300, tolerance=0.3, spikeRateThreshold=2.5, includeITI=true);

% Filter by spike rate
msr = arrayfun(@(eu) eu.SpikeRateStats.median, eu);
p.minSpikeRate = 15;
c.isSNr = msr >= p.minSpikeRate;

eu = eu(c.isSNr & ~c.isDrifting);

% Remove duplicates (slow, pairwise comparisons)
[eu, isDuplicate] = eu.removeDuplicates(0.7);

eu.save('C:\SERVER\Units\SNr_BiPOLES\SingleUnit_NonDuplicate_NonDrift_SNr')

