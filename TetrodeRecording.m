classdef TetrodeRecording < handle
	properties
		System = ''
		Files = []
		Path = []
		Part = [1, 1]
		Notes
		FrequencyParameters
		ChannelMap
		SelectedChannels
		Spikes
		DigitalEvents
		AnalogIn
		StartTime
	end

	properties (Transient)
		Amplifier
		BoardDigIn
		BoardADC
		NEV
		NSx
        IMEC
        NIDQ
        UserData
	end

	%----------------------------------------------------
	%		Methods
	%----------------------------------------------------
	methods
		function obj = TetrodeRecording(data, timestamps, sampleRate)
			if nargin > 0
				obj.Amplifier.Data = data;
				obj.Amplifier.Timestamps = timestamps;
				obj.FrequencyParameters.AmplifierSampleRate = sampleRate;
				obj.Files = 'mouse_yyyymmdd';
				obj.Path = 'Z:\mouse_yyyymmdd\';
			end
		end

		function Preview(obj, varargin)
			p = inputParser;
			addParameter(p, 'Duration', [300, 360], @isnumeric); % start:stop in seconds
			addParameter(p, 'Channels', [], @isnumeric);
			addParameter(p, 'ChunkSize', 10, @isnumeric);
			addParameter(p, 'HideResults', false, @islogical);
			addParameter(p, 'Rig', 1, @isnumeric);
			parse(p, varargin{:});
			duration 		= p.Results.Duration;
			channels 		= p.Results.Channels;
			chunkSize 		= p.Results.ChunkSize;
			hideResults 	= p.Results.HideResults;
			rig 			= p.Results.Rig;

			if isempty(obj.Path)
				obj.SelectFiles();
			end
			obj.ReadFiles(chunkSize, 'Rig', rig, 'Duration', duration, 'NumSigmas', 2.5, 'NumSigmasReturn', 1.25, 'NumSigmasReject', 20, 'WaveformWindow', [-0.5, 1.5]);
			obj.SpikeSort(channels, 'ClusterMethod', 'kmeans', 'FeatureMethod', 'PCA', 'Dimension', 4);
			if ~hideResults
				obj.PlotAllChannels('plotMethod', 'mean');
			end
		end

        function expName = GetExpName(obj, varargin)
            p = inputParser();
            p.addParameter('includeSuffix', true, @islogical)
            p.parse(varargin{:})
            r = p.Results;

            switch lower(obj.System)
                case 'neuropixel'
                    expName = strsplit(obj.Files.imec, '.imec');
                    expName = expName{1};
                    
                    if ~r.includeSuffix
                        expName = strsplit(expName, '_');
                        expName = strjoin(expName(1:2), '_');
                    end
                otherwise
			        expName = strsplit(obj.Path, '\');
			        expName = expName{end - 1};
        
                    if ~r.includeSuffix
                        expName = strsplit(expName, '_');
                        expName = strjoin(expName(1:2), '_');
                    end
            end
		end

        function animalName = GetAnimalName(obj)
            animalName = strsplit(obj.GetExpName(includeSuffix=false), '_');
            animalName = animalName{1};
        end

		function startTime = GetStartTime(obj)
			if isempty(obj.StartTime)
                if strcmpi(obj.System, 'intan')
                    startTime = [];
                elseif strcmpi(obj.System, 'blackrock')
                    if isempty(obj.NEV)
                        NEV = openNEV([obj.Path, obj.Files{1}], 'nosave', 'nomat');
                        startTime = NEV.MetaTags.DateTimeRaw;
                    else
                        startTime = obj.NEV.MetaTags.DateTimeRaw;
                    end
                    startTime(7) = startTime(7) + startTime(8)/1000;
                    startTime = startTime([1,2,4,5,6,7]);
                    startTime = datetime(startTime, 'TimeZone', 'UTC');
                    obj.StartTime = startTime;
                elseif strcmpi(obj.System, 'neuropixel')
                    startTime = [];
                else
                    error('Unrecognized system %s', obj.System);
                end
			else
				startTime = obj.StartTime;
			end
		end

        function SelectFiles(obj, varargin)
            p = inputParser();
            p.addParameter('NeuropixelPath', '', @ischar)
            p.parse(varargin{:})
            neuropixelPath = p.Results.NeuropixelPath;
            
            if isempty(neuropixelPath)
			    [files, path, filterindex] = uigetfile({'*.nev; *.ns*; *.ccf', 'Blackrock Files (*.nev, *.ns*, *.ccf)'; '*.rhd', 'Intan RHD2000 Files (*.rhd)'; '*.ap.bin', 'SpikeGLX Files (*.ap.bin)'}, 'Select files', 'MultiSelect', 'on');
            else
                if isfile(neuropixelPath)
                    [path, files, ext] = fileparts(neuropixelPath);
                    files = strjoin(files, ext, '');
                    filterindex = 3;
                elseif isfolder(neuropixelPath)
                    s = dir(fullfile(neuropixelPath, '*.imec0.ap.bin'));
                    if isempty(s)
                        s = dir(fullfile(neuropixelPath, sprintf('**\\*.imec0.ap.bin')));
                    end
                    if isempty(s)
                        s = dir(fullfile(neuropixelPath, sprintf('**\\**\\*.imec0.ap.bin')));
                    end
                    assert(~isempty(s), 'Invalid neuropixelPath: ''%s''', neuropixelPath)
                    path = s.folder;
                    files = s.name;
                    filterindex = 3;
                else
                    error('Invalid neuropixelPath: ''%s''', neuropixelPath);
                end
            end

			switch filterindex
				case 1
					obj.System = 'Blackrock';
                    obj.Files = files;
                    obj.Path = path;
				case 2
					obj.System = 'Intan';
                    obj.Files = files;
                    obj.Path = path;
                case 3
                    obj.System = 'Neuropixel';
                    imecFile = files;
                    imecPath = path;
                    sessionName = strsplit(imecFile, '.imec0');
                    sessionName = sessionName{1};
                    files = dir(sprintf('%s\\%s.nidq.bin', imecPath, sessionName));
                    if isempty(files)
                        files = dir(sprintf('%s\\..\\%s.nidq.bin', imecPath, sessionName));
                        assert(~isempty(files), 'Cannot file nidaq file.')
                    end
                    nidqFile = files.name;
                    nidqPath = [files.folder, '\'];
                    obj.Files = struct(imec=imecFile, nidq=nidqFile);
                    obj.Path = struct(imec=imecPath, nidq=nidqPath);
            end
		end

        % Read raw data files, extract spikes and digital events
		function ReadFiles(obj, varargin)
			p = inputParser;
			addOptional(p, 'ChunkSize', 2, @isnumeric);
			addParameter(p, 'Duration', [], @isnumeric); % [0, 60] to read 0 - 60 seconds of data. For blackrock/neuropixel only
			addParameter(p, 'SubstractMean', false, @islogical);
			addParameter(p, 'SubstractMedian', false, @islogical);
			addParameter(p, 'RemoveTransient', false, @islogical);
			addParameter(p, 'DigitalChannels', 'auto', @(x) iscell(x) || ischar(x)); % 'auto', or custom, e.g. {'Cue', 4; 'Press', 2; 'Lick', 3; 'Reward', 5}
			addParameter(p, 'AnalogChannels', 'auto', @(x) iscell(x) || ischar(x)); % 'auto', or custom, e.g. {'AccX', 1; 'AccY', 2; 'AccZ', 3;}
			addParameter(p, 'Channels', [], @isnumeric);
			addParameter(p, 'ChannelsOnRig', NaN, @isnumeric);
			addParameter(p, 'NumSigmas', 4, @isnumeric);
			addParameter(p, 'NumSigmasReturn', [], @isnumeric);
			addParameter(p, 'NumSigmasReject', [], @isnumeric);
            addParameter(p, 'MaxMicroVolts', 750, @isnumeric);
            addParameter(p, 'MinThresholdMicroVolts', 15, @isnumeric);
            addParameter(p, 'MaxThresholdMicroVolts', 75, @isnumeric);
			addParameter(p, 'Direction', 'negative', @ischar);
			addParameter(p, 'WaveformWindow', [-1.25, 1.25], @isnumeric);
			addParameter(p, 'Rig', 1, @isnumeric);
			addParameter(p, 'DetectSpikes', true, @islogical);
			addParameter(p, 'DetectEvents', true, @islogical);
			parse(p, varargin{:});
			chunkSize 		= p.Results.ChunkSize;
			duration 		= p.Results.Duration;
			substractMean 	= p.Results.SubstractMean;
			substractMedian = p.Results.SubstractMedian;
			removeTransient = p.Results.RemoveTransient;
			digitalChannels = p.Results.DigitalChannels;
			analogChannels 	= p.Results.AnalogChannels;
			channels 		= p.Results.Channels;
			channelsOnRig	= p.Results.ChannelsOnRig;
			numSigmas 		= p.Results.NumSigmas;
			numSigmasReturn = p.Results.NumSigmasReturn;
			numSigmasReject = p.Results.NumSigmasReject;
			direction 		= p.Results.Direction;
			waveformWindow 	= p.Results.WaveformWindow;
			rig 			= p.Results.Rig;
			detectSpikes	= p.Results.DetectSpikes;
            detectEvents	= p.Results.DetectEvents;
            maxMicroVolts = p.Results.MaxMicroVolts;
            minThresholdMicroVolts = p.Results.MinThresholdMicroVolts;
            maxThresholdMicroVolts = p.Results.MaxThresholdMicroVolts;

			switch lower(obj.System)
				case 'intan'
		            files = obj.Files;
		            numChunks = ceil(length(files)/chunkSize);
					for iChunk = 1:numChunks
						TetrodeRecording.TTS(['Processing chunk ', num2str(iChunk), '/', num2str(numChunks), ':\n']);
						obj.ReadIntan(obj.Files((iChunk - 1)*chunkSize + 1:min(iChunk*chunkSize, length(obj.Files))))
% 						obj.GenerateChannelMap('HeadstageType', 'Intan');
						if substractMean
							obj.SubstractMean();
						end
						if substractMedian
							obj.SubstractMedian();
						end
						if removeTransient
							obj.RemoveTransient();
						end
						if isempty(channels)
% 							channels = obj.MapChannel_RawToTetrode([obj.Amplifier.Channels.NativeOrder] + 1);
                            channels = [obj.Amplifier.Channels.NativeOrder] + 1;
                        end
%                         if strcmpi(digitalChannels, 'auto')
%                             digitalChannels = {'Cue', 1; 'Reward', 2; 'Lick', 3; 'Press', 4; 'LED', 5; 'Opto', 6};
%                         end
						obj.GetDigitalData('ChannelLabels', digitalChannels, 'Append', iChunk > 1);
						obj.GetAnalogData('ChannelLabels', analogChannels, 'Append', iChunk > 1);
						if detectSpikes
						    obj.SpikeDetect(channels, 'NumSigmas', numSigmas, 'NumSigmasReturn', numSigmasReturn, 'NumSigmasReject', numSigmasReject, 'WaveformWindow', waveformWindow, 'Direction', direction, 'Append', iChunk > 1);
						    obj.ClearCache();
                        end     
					end
					% obj.GetDigitalEvents(true);
				case 'blackrock'
					if ~detectEvents
						digitalChannels = {};
					else
						if rig == 1
							digitalChannels = {'Cue', 0; 'Reward', 1; 'Lick', 2; 'Press', 3; 'Stim', 4};
						elseif rig == 2
							digitalChannels = {'Cue', 15; 'Reward', 14; 'Lick', 13; 'Press', 12; 'Stim', 11};
						end
					end
					% First read
					if isnan(channelsOnRig)
						obj.ReadBlackrock('DigitalChannels', digitalChannels, 'Duration', duration);
						obj.ChannelMap.Rig1 = find(ismember([obj.NSx.ElectrodesInfo.ElectrodeID], 1:32));
						obj.ChannelMap.Rig2 = find(ismember([obj.NSx.ElectrodesInfo.ElectrodeID], 65:96));
						if rig == 1
							channelsOnRig = obj.ChannelMap.Rig1;
						elseif rig == 2
							channelsOnRig = obj.ChannelMap.Rig2;
						end
						obj.Amplifier.Data = obj.Amplifier.Data(channelsOnRig, :);
						if detectSpikes
							obj.SpikeDetect(1:size(obj.Amplifier.Data, 1), 'NumSigmas', numSigmas, 'NumSigmasReturn', numSigmasReturn, 'NumSigmasReject', numSigmasReject, 'WaveformWindow', waveformWindow, 'Direction', direction, 'Append', false);
						end
					% Second read
                    % (HLF 20250808: I think this is
                    % because sometimes we read a few channels at a time so
                    % we don't need to redo rig detection on subsequent
                    % reads, this is being supplied by ProcessFolder(...)
					else
						channelsToRead = channelsOnRig(channels);
						obj.ReadBlackrock('Channels', channelsToRead, 'DigitalChannels', digitalChannels, 'Duration', duration);
						if detectSpikes
							obj.SpikeDetect(1:size(obj.Amplifier.Data, 1), 'NumSigmas', numSigmas, 'NumSigmasReturn', numSigmasReturn, 'NumSigmasReject', numSigmasReject, 'WaveformWindow', waveformWindow, 'Direction', direction, 'Append', false);
						end
					end
					if detectSpikes
						obj.ClearCache();
                    end
                case 'neuropixel'
                    if isempty(channels)
                        channels = 1:384;
                    end
                    obj.NIDQ = [];
                    TEST_MAX_TIME = Inf;
                    if length(duration) == 1
                        eof = false;
                        timeWindow = [0, duration];
                        chunkIndex = 1;
                        while ~eof && timeWindow(2) <= TEST_MAX_TIME
                            eof = obj.ReadIMEC(Channels=channels, TimeWindow=timeWindow, ReadMode='preallocate');
                            if detectSpikes
                                obj.SpikeDetect(1:size(obj.Amplifier.Data, 1), NumSigmas=numSigmas, NumSigmasReturn=numSigmasReturn, NumSigmasReject=numSigmasReject, ...
                                    WaveformWindow=waveformWindow, Direction=direction, Append=false, MaxMicroVolts=maxMicroVolts, MinThresholdMicroVolts=minThresholdMicroVolts, MaxThresholdMicroVolts=maxThresholdMicroVolts, UseClampedThresholdInsteadOfSigma=true);
                                obj.SaveSpikes(ChunkIndex=chunkIndex);
                                obj.ClearCache(Spikes=true);
                            else
                                obj.ClearCache();
                            end
                            timeWindow = timeWindow + duration;
                            chunkIndex = chunkIndex + 1;
                        end
    
                        eof = false;
                        timeWindow = [0, duration];
                        while ~eof && timeWindow(2) <= TEST_MAX_TIME
                            eof = obj.ReadNIDQ(TimeWindow=timeWindow, ReadMode='preallocate');
                            timeWindow = timeWindow + duration;
                        end
                    else
                        obj.ReadIMEC(Channels=channels, TimeWindow=duration, ReadMode='simple');
                        if detectSpikes
                            obj.SpikeDetect(1:size(obj.Amplifier.Data, 1), NumSigmas=numSigmas, NumSigmasReturn=numSigmasReturn, NumSigmasReject=numSigmasReject, ...
                                WaveformWindow=waveformWindow, Direction=direction, Append=false, MaxMicroVolts=maxMicroVolts, MinThresholdMicroVolts=minThresholdMicroVolts, MaxThresholdMicroVolts=maxThresholdMicroVolts, UseClampedThresholdInsteadOfSigma=true);
                        end
                        obj.ReadNIDQ(TimeWindow=duration, ReadMode='simple');
                    end
			end
			obj.GetStartTime();
        end

        function SaveSpikes(obj, varargin)
            p = inputParser();
            p.addParameter('Channels', [], @isnumeric);
            p.addParameter('ChunkIndex', [], @isnumeric);
            p.addParameter('Path', 'Spikes', @ischar)
            p.parse(varargin{:});
            channels = p.Results.Channels;
            chunkIndex = p.Results.ChunkIndex;

            expName = obj.GetExpName(includeSuffix=false);
            if isstruct(obj.Path) && isfield(obj.Path, 'nidq')
                pathName = fullfile(obj.Path.nidq, p.Results.Path);
            elseif ischar(obj.Path)
                pathName = fullfile(obj.Path, p.Results.Path);
            else
                error();
            end
            if ~exist(pathName, 'dir')
                mkdir(pathName);
            end
            for i = 1:length(obj.Spikes)
                iChannel = obj.Spikes(i).Channel;
                if isempty(iChannel)
                    continue
                end
                if ~isempty(channels) && ~ismember(iChannel, channels)
                    continue
                end
                spikes = obj.Spikes(i);
                if ~isempty(chunkIndex)
                    fileName = sprintf('%s_Chn%03i_%06i.mat', expName, iChannel, chunkIndex);
                else
                    fileName = sprintf('%s_Chn%03i.mat', expName, iChannel);
                end
                save(fullfile(pathName, fileName), 'spikes', '-mat', '-v7.3')
            end
            if isstruct(obj.Path) && isfield(obj.Path, 'nidq')
                obj.Path.SavedSpikes = pathName;
            end
        end

        function LoadSpikes(obj, channels, varargin)
            p = inputParser();
            p.addRequired('Channels', @isnumeric);
            p.addParameter('Path', 'Spikes', @ischar)
            p.addParameter('ExpName', '', @ischar)
            p.parse(channels, varargin{:});
            channels = p.Results.Channels;
            path = p.Results.Path;
            expName = p.Results.ExpName;

            if ~exist(path, 'dir')
                switch lower(obj.System)
                    case 'intan'
                        path = fullfile(obj.Path, path);
                    case 'neuropixel'
                        path = fullfile(obj.Path.nidq, path);
                    otherwise
                        error()
                end
                if ~exist(path, 'dir')
                    error('Cannot locate folder: %s', path);
                end
            end

            if isempty(expName)
                expName = obj.GetExpName(includeSuffix=false);
            end
            for iChannel = channels(:)'
                files = dir(fullfile(path, sprintf('%s_Chn%03i*.mat', expName, iChannel)));
                if isempty(files)
                    warning('No spike files found for channels %i (%s)', iChannel, fullfile(path, sprintf('%s_Chn%03i*.mat', expName, iChannel)));
                    continue
                end

                % clear existing
                if ~isempty(obj.Spikes) && length(obj.Spikes) >= iChannel
                    chunk = load(fullfile(files(1).folder, files(1).name), 'spikes');
                    for fn = string(fieldnames(chunk.spikes))'
                        if isfield(obj.Spikes(iChannel), fn) && ~isempty(obj.Spikes(iChannel).(fn))
                            obj.Spikes(iChannel).(fn) = [];
                            warning('Data in Spikes(%i).%s is being overwritten.', iChannel, fn)
                        end
                    end
                end

                for iChunk = 1:length(files)
                    chunk = load(fullfile(files(iChunk).folder, files(iChunk).name), 'spikes');
                    if ~isfield(chunk, 'spikes')
                        continue
                    end
                    if isempty(obj.Spikes) || length(obj.Spikes) < iChannel || ~isfield(obj.Spikes, 'Timestamps') || isempty(obj.Spikes(iChannel).Timestamps)
                        for fn = string(fieldnames(chunk.spikes))'
                            obj.Spikes(iChannel).(fn) = chunk.spikes.(fn);
                        end
                    else
                        for fn = string(fieldnames(chunk.spikes))'
                            switch fn  
                                case 'Channel'
                                    assert(chunk.spikes.Channel == iChannel)
                                    assert(chunk.spikes.Channel == obj.Spikes(iChannel).Channel)
                                case {'SampleIndex', 'Timestamps'}
                                    obj.Spikes(iChannel).(fn) = horzcat(obj.Spikes(iChannel).(fn), chunk.spikes.(fn));
                                case 'Waveforms'
                                    obj.Spikes(iChannel).(fn) = vertcat(obj.Spikes(iChannel).(fn), chunk.spikes.(fn));
                                case {'WaveformTimestamps', 'WaveformWindow'}
                                    assert(isequal(obj.Spikes(iChannel).(fn), chunk.spikes.(fn)), 'Values in field "%s" should be equal across chunks.', fn)
                                case 'Threshold'
                                    for subfn = string(fieldnames(chunk.spikes.Threshold))'
                                        if isnumeric(chunk.spikes.Threshold.(subfn))
                                            obj.Spikes(iChannel).Threshold.(subfn) = horzcat(obj.Spikes(iChannel).Threshold.(subfn), chunk.spikes.Threshold.(subfn));
                                        elseif ischar(chunk.spikes.Threshold.(subfn))
                                            obj.Spikes(iChannel).Threshold.(subfn) = horzcat(string(obj.Spikes(iChannel).Threshold.(subfn)), string(chunk.spikes.Threshold.(subfn)));                                            
                                        else
                                            error('Unsupported field type for Threshold.%s', subfn);
                                        end
                                    end
                                otherwise
                                    error('Unknown field name %s', fn)
                            end
                        end
                    end
                end
            end
        end

        function SaveNeuropixelIO(obj, varargin)
            p = inputParser();
            p.addParameter('Path', '', @ischar)
            p.parse(varargin{:})
            pathName = p.Results.Path;

            expName = obj.GetExpName(includeSuffix=false);
            if isempty(pathName)
                pathName = fullfile(obj.Path.nidq, 'IO');
            end
            if ~exist(pathName, 'dir')
                mkdir(pathName)
            end

            for instrument = ["NIDQ", "IMEC"]
                fileName = sprintf('%s_IO_%s.mat', expName, instrument);
                S = obj.(instrument);
                save(fullfile(pathName, fileName), '-struct', 'S', '-v7.3');
            end
        end

        function LoadNeuropixelIO(obj, varargin)
            p = inputParser();
            p.addParameter('Path', '', @ischar)
            p.parse(varargin{:})
            pathName = p.Results.Path;

            expName = obj.GetExpName(includeSuffix=false);
            if isempty(pathName)
                pathName = fullfile(obj.Path.nidq, 'IO');
            end
            files = dir(fullfile(pathName, sprintf('%s_IO_*.mat', expName)));
            if isempty(files)
                pathName = uigetdir(obj.Path.nidq);
            end
            files = dir(fullfile(pathName, sprintf('%s_IO_*.mat', expName)));
            if isempty(files)
                error('IO files not found');
            end

            for instrument = ["NIDQ", "IMEC"]
                fileName = sprintf('%s_IO_%s.mat', expName, instrument);
                S = load(fullfile(pathName, fileName));
                obj.(instrument) = S;
            end
        end

        function ParseNeuropixelIO(obj, varargin)
            p = inputParser();
			p.addParameter('DigitalChannels', 'auto', @(x) iscell(x) || ischar(x)); % 'auto', or custom, e.g. {'Cue', 4; 'Press', 2; 'Lick', 3; 'Reward', 5}
			p.addParameter('AnalogChannels', 'auto', @(x) iscell(x) || ischar(x)); % 'auto', or custom, e.g. {'AccX', 1; 'AccY', 2; 'AccZ', 3;}            
            p.addParameter('Sync', true, @islogical); % True to synchronize NIDQ to IMEC using the Sync channels (0.5Hz square waves).
            p.addParameter('StimAnalogThreshold', 0.1, @isnumeric); % Set to number (volts) to parse two analog channels into StimOn, StimOff events
            p.parse(varargin{:});
            digitalChannels = p.Results.DigitalChannels;
            analogChannels = p.Results.AnalogChannels;
            sync = p.Results.Sync;
            stimAnalogThreshold = p.Results.StimAnalogThreshold;

            if strcmpi(digitalChannels, 'auto')
                digitalChannels = {'Sync', 0; 'Lick', 1; 'Press', 2; 'Reward', 3; 'Mot1Busy', 4; 'Mot2Busy', 5; 'CueLeft', 6; 'CueRight', 7};
            end
            if strcmpi(analogChannels, 'auto')
                analogChannels = {'LaserModBlue', 0; 'LaserModRed', 1};
            end

            % Read digital events from NIDQ
            for i = 1:size(digitalChannels, 1)
                channelName = digitalChannels{i, 1};
                channelIndex = digitalChannels{i, 2} + 1;
                [obj.DigitalEvents.(sprintf('%sOn', channelName)), obj.DigitalEvents.(sprintf('%sOff', channelName))] = TetrodeRecording.FindEdges(bitget(obj.NIDQ.Data(end, :), channelIndex, 'int16'), obj.NIDQ.Timestamps, StartingHighCountsAsOn=~strcmpi(channelName, 'Sync'));
            end
%             assert(isequal(size(obj.NIDQ.Data), [size(analogChannels, 1) + 1, obj.NIDQ.NumSamplesRead]));

            % Read analog data from NIDQ
            % Scale to real units (V)
            assert(max([analogChannels{:, 2}])+2 == size(obj.NIDQ.Data, 1), 'Not implemented: please read all analog input channels 0 to %i.', size(obj.NIDQ.Data, 1)-2)

            obj.AnalogIn.ChannelNames = cell(size(analogChannels, 1), 1);
            obj.AnalogIn.ChannelIndex = NaN(size(analogChannels, 1), 1);
            for i = 1:size(analogChannels, 1)
                obj.AnalogIn.ChannelNames{i} = analogChannels{i, 1};
                obj.AnalogIn.ChannelIndex(i) = analogChannels{i, 2} + 1;
            end
            meta = obj.ReadNeuropixelMeta();
            obj.AnalogIn.Data = SGLX_readMeta.GainCorrectNI(double(obj.NIDQ.Data(1:end-1, :)), 1 : size(obj.NIDQ.Data, 1)-1, meta.nidq);
            obj.AnalogIn.Timestamps = obj.NIDQ.Timestamps;

            if sync
%                 assert(isequal(size(obj.IMEC.Data), [1, obj.IMEC.NumSamplesRead]));
                [imecSyncOn, imecSyncOff] = obj.FindEdges(obj.IMEC.Data, obj.IMEC.Timestamps, StartingHighCountsAsOn=false);

                nidqSync = sort([obj.DigitalEvents.SyncOn(:)', obj.DigitalEvents.SyncOff(:)'], 'ascend');
                nidqSync = [0, nidqSync(:)'];

                imecSync = sort([imecSyncOn(:)', imecSyncOff(:)'], 'ascend');
                imecSync = [0, imecSync(:)'];

                if length(nidqSync) ~= length(imecSync)
                    shortestLength = min(length(nidqSync), length(imecSync));
                    warning('imecSync has %i on/off events while nidqSync has %i. The first %i are assumed common and the tail has been trimmed.', length(nidqSync), length(imecSync), shortestLength);
                    nidqSync = nidqSync(1:shortestLength);
                    imecSync = imecSync(1:shortestLength);
                end
                assert(length(imecSync)==length(nidqSync))

                % Correct NI(DigitalEvents) timestamps to IMEC(spike) timestamps
                if ~isfield(obj.DigitalEvents, 'NIDQRaw')
                    obj.DigitalEvents.NIDQRaw = obj.DigitalEvents;
                end
                for i = 1:size(digitalChannels, 1)
                    channelName = digitalChannels{i, 1};
                    obj.DigitalEvents.(sprintf('%sOn', channelName)) = interp1(nidqSync, imecSync, obj.DigitalEvents.NIDQRaw.(sprintf('%sOn', channelName)), 'linear', 'extrap');
                    obj.DigitalEvents.(sprintf('%sOff', channelName)) = interp1(nidqSync, imecSync, obj.DigitalEvents.NIDQRaw.(sprintf('%sOff', channelName)), 'linear', 'extrap');
                end

                % Correct NI(Analog) timestamps to IMEC(spike) timestamps
                obj.AnalogIn.Timestamps = interp1(nidqSync, imecSync, obj.AnalogIn.Timestamps, 'linear', 'extrap');
            end

            % Detect stim events
            if ~isempty(stimAnalogThreshold) && ~isnan(stimAnalogThreshold)
                stimOn = [];
                stimOff = [];
                for iChannel = 1:length(obj.AnalogIn.ChannelNames)
                    channelName = obj.AnalogIn.ChannelNames{iChannel};
                    channelIndex = obj.AnalogIn.ChannelIndex(iChannel);
                    if ~ismember(channelName, {'LaserModBlue', 'LaserModRed', 'LEDModBlue', 'LEDModRed', 'StimModBlue', 'StimModRed', 'Stim1', 'Stim2'})
                        warning('Analog input channel %i "%s" not parsed as stim. To parse as stim, it''s name must be one of {''LaserModBlue'', ''LaserModRed'', ''LEDModBlue'', ''LEDModRed'', ''StimModBlue'', ''StimModRed'', ''Stim1'', ''Stim2''}.', channelIndex, channelName);
                        continue
                    end
                    [obj.DigitalEvents.(sprintf('%sOn', channelName)), obj.DigitalEvents.(sprintf('%sOff', channelName))] = obj.FindEdges(obj.AnalogIn.Data(channelIndex, :) >= stimAnalogThreshold, obj.AnalogIn.Timestamps, StartingHighCountsAsOn=true);
                    stimOn = horzcat(stimOn, obj.DigitalEvents.(sprintf('%sOn', channelName)));
                    stimOff = horzcat(stimOff, obj.DigitalEvents.(sprintf('%sOff', channelName)));
                end
                obj.DigitalEvents.StimOn = sort(stimOn, 'ascend');
                obj.DigitalEvents.StimOff = sort(stimOff, 'ascend');
            end
        end
     
		function ReadBlackrock(obj, varargin)
			p = inputParser;
			addParameter(p, 'Channels', [], @isnumeric);
			addParameter(p, 'DigitalChannels', {'Lever', 1; 'Lick', 2; 'Cue', 4; 'Reward', 7}, @iscell); % {'Lever', 1; 'Lick', 2; 'Cue', 4; 'Reward', 7}
			addParameter(p, 'Duration', [], @isnumeric); % [0, 60] seconds
			parse(p, varargin{:});
			channels 		= p.Results.Channels;
			digitalChannels = p.Results.DigitalChannels;
			duration 		= p.Results.Duration;

			if ~isempty(duration) && length(duration) == 2
				duration = ['t:', num2str(duration(1)), ':', num2str(duration(2))];
			else
				duration = [];
			end

			tic, TetrodeRecording.TTS(['	Loading data (', obj.GetExpName(), ')...'])
			% Load NEV
			isNEV = contains(obj.Files, '.nev'); 
			if nnz(isNEV) == 1
				filename = [obj.Path, obj.Files{isNEV}];
				if isempty(duration)
					obj.NEV = openNEV(filename, 'nosave', 'nomat');
				else
					obj.NEV = openNEV(filename, 'nosave', 'nomat', duration);
				end
			elseif nnz(isNEV) > 1
				warning('More than one NEV file specified so none will be loaded. Digital events might be missing.')
			else
				warning('No NEV file loaded. Digital events might be missing.')
			end

			% Load NSx
			isNSx = contains(obj.Files, '.ns'); 
			if nnz(isNSx) == 1
				filename = [obj.Path, obj.Files{isNSx}];
				if isempty(channels)
					if isempty(duration)
						obj.NSx = openNSx(filename);
					else
						obj.NSx = openNSx(filename, 'duration', duration, 'sec');
					end
				else
					if isempty(duration)
						obj.NSx = openNSx(filename, 'channels', channels);
					else
						obj.NSx = openNSx(filename, 'channels', channels, 'duration', duration, 'sec');
					end
				end
			elseif nnz(isNSx) > 1
				warning('More than one NSx file specified so none will be loaded.')
			else
				warning('No NSx file specified.')
			end
			TetrodeRecording.TTS(['Done(', num2str(toc, '%.2f'), ' seconds).\n'])

			% Process amplifier data
			sampleRate = obj.NSx.MetaTags.SamplingFreq;
			obj.FrequencyParameters.AmplifierSampleRate = sampleRate;
			numSamples = obj.NSx.MetaTags.DataPoints(end);

			obj.Amplifier.NumSamples = numSamples;
			obj.Amplifier.Timestamps = (0:(numSamples - 1))/sampleRate;
			if iscell(obj.NSx.Data)
				obj.Amplifier.Data = [obj.NSx.Data{end}];
				obj.FrequencyParameters.SysInitDelay.NumSamples = length(obj.NSx.Data{1});
				obj.FrequencyParameters.SysInitDelay.Duration = length(obj.NSx.Data{1})/sampleRate;
				obj.FrequencyParameters.SysInitDelay.DataTrimmed = true;
				warning(['For some readon data was truncated into ', num2str(length(obj.NSx.Data)), ' chunk (', mat2str(cellfun(@(x) length(x)/sampleRate, obj.NSx.Data)),'). Timestamps: ', mat2str(obj.NSx.MetaTags.Timestamp),'. If its only ywo parts and the first chunk is a few seconds long or less, then its discarded data recorded by rig 1 before rig 2 starts recording. If it''s more than a few seconds long or there are more than one data chunk, then you''re screwed because data acquisition was paused and then manually resumed - possibly due to disk being full.']);
			else
				obj.FrequencyParameters.SysInitDelay.NumSamples = NaN;
				obj.FrequencyParameters.SysInitDelay.Duration = NaN;
				obj.FrequencyParameters.SysInitDelay.DataTrimmed = false;
				obj.Amplifier.Data = obj.NSx.Data;
			end
			obj.NSx.Data = [];

			% Parse digital events
			if ~isempty(digitalChannels)
				digitalData = flip(dec2bin(obj.NEV.Data.SerialDigitalIO.UnparsedData), 2);
				digitalTimestamps = obj.NEV.Data.SerialDigitalIO.TimeStampSec;

				for iChannel = 1:size(digitalChannels, 1)
					iBit = digitalChannels{iChannel, 2} + 1;
					channelName = digitalChannels{iChannel, 1};
					[obj.DigitalEvents.([channelName, 'On']), obj.DigitalEvents.([channelName, 'Off'])] = obj.FindEdges(transpose(digitalData(:, iBit)), digitalTimestamps);
				end
			end
		end

		function ReadDigitalEvents(obj)
			% Determine digital channels
			rig = TetrodeRecording.GetRig(obj.Path);
			if rig == 1
				digitalChannels = {'Cue', 0; 'Reward', 1; 'Lick', 2; 'Press', 3; 'Stim', 4};
			elseif rig == 2
				digitalChannels = {'Cue', 15; 'Reward', 14; 'Lick', 13; 'Press', 12; 'Stim', 11};
			end

			% Load NEV
			isNEV = contains(obj.Files, '.nev'); 
			if nnz(isNEV) == 1
				filename = [obj.Path, obj.Files{isNEV}];
				obj.NEV = openNEV(filename, 'nosave', 'nomat');
			elseif nnz(isNEV) > 1
				warning('More than one NEV file specified so none will be loaded. Digital events might be missing.')
			else
				warning('No NEV file loaded. Digital events might be missing.')
			end

			% Parse digital events
			digitalData = flip(dec2bin(obj.NEV.Data.SerialDigitalIO.UnparsedData), 2);
			digitalTimestamps = obj.NEV.Data.SerialDigitalIO.TimeStampSec;

			for iChannel = 1:size(digitalChannels, 1)
				iBit = digitalChannels{iChannel, 2} + 1;
				channelName = digitalChannels{iChannel, 1};
				[obj.DigitalEvents.([channelName, 'On']), obj.DigitalEvents.([channelName, 'Off'])] = obj.FindEdges(transpose(digitalData(:, iBit)), digitalTimestamps);
			end
			obj.NEV = [];
        end

        function ReadDigitalEventsFromArduino(obj, events, varargin)
            p = inputParser();
            p.addRequired('events', @iscell)
            p.addParameter('refArduinoEvent', 'CueOn')
            p.addParameter('refEphysEvent', 'CUE_ON')
            p.parse(events, varargin{:})
            r = p.Results;
            
            % Try to find the experiment
            expName = obj.GetExpName(includeSuffix=false);
            animalName = obj.GetAnimalName();
            path = sprintf("C:\\SERVER\\%s\\%s\\%s.mat", animalName, expName, expName);
            assert(isfile(path), 'Cannot find ArduinoConnection experiment file at %s', path)
            ar = load(path);
            ar = ar.obj;
            
            % Get arduino ref event timestamps (millis)
            ie = find(strcmpi(ar.EventMarkerNames, r.refArduinoEvent));
            assert(~isempty(ie), "Cannot find event marker with name ''%s''", r.refArduinoEvent);
            tArduinoRef = ar.EventMarkersUntrimmed(ar.EventMarkersUntrimmed(:, 1)==ie, 2);

            % Get ephys ref event timestamps
            tEphysRef = obj.DigitalEvents.(r.refEphysEvent);

            assert(length(tArduinoRef) == length(tEphysRef), 'Number of reference events do not match, Arduino has %i %s events, while ephys has %i %s events.', ...
                r.refArduinoEvent, length(tArduinoRef), r.refEphysEvent, length(tEphysRef))

            for e = reshape(r.events, 1, [])
                e = e{1};
                ie = find(strcmpi(ar.EventMarkerNames, e));
                assert(~isempty(ie), "Cannot find event marker with name ''%s''", e)
                tArduino = ar.EventMarkersUntrimmed(ar.EventMarkersUntrimmed(:, 1)==ie, 2); % Arduino millis timestamp
                tEphys = interp1(tArduinoRef, tEphysRef, tArduino, 'linear', 'extrap');
                obj.DigitalEvents.(e) = reshape(tEphys, 1, []);
            end
            
        end

        function ReadIntan(obj, files, varargin)
            p = inputParser();
            p.addParameter('Channels', [], @isnumeric);
            p.addParameter('ReadDigital', true, @islogical);
            p.addParameter('ReadAnalog', true, @islogical);
            p.addParameter('SubtractMedian', false, @islogical)
            p.addParameter('SubtractMean', false, @islogical)
            p.parse(varargin{:})
            channels = p.Results.Channels;
            readDigital = p.Results.ReadDigital;
            readAnalog = p.Results.ReadAnalog;
            subtractMedian = p.Results.SubtractMedian;
            subtractMean = p.Results.SubtractMean;

			TetrodeRecording.TTS(['	Loading data:\n'])
			for iFile = 1:length(files)
				filename = [obj.Path, files{iFile}];

				if exist(filename, 'file') ~= 2
					error(['File ', filename, ' not found.']);
				end

				fid = fopen(filename, 'r');
				s = dir(filename);
				filesize = s.bytes;

				% Check 'magic number' at beginning of file to make sure this is an Intan Technologies RHD2000 data file.
				magic_number = fread(fid, 1, 'uint32');
				if magic_number ~= hex2dec('c6912702')
					error('Unrecognized file type.');
				end

				% Read version number.
				data_file_main_version_number = fread(fid, 1, 'int16');
				data_file_secondary_version_number = fread(fid, 1, 'int16');

				if (data_file_main_version_number == 1)
					num_samples_per_data_block = 60;
				else
					num_samples_per_data_block = 128;
				end

				% Read information of sampling rate and amplifier frequency settings.
				sample_rate = fread(fid, 1, 'single');
				dsp_enabled = fread(fid, 1, 'int16');
				actual_dsp_cutoff_frequency = fread(fid, 1, 'single');
				actual_lower_bandwidth = fread(fid, 1, 'single');
				actual_upper_bandwidth = fread(fid, 1, 'single');

				desired_dsp_cutoff_frequency = fread(fid, 1, 'single');
				desired_lower_bandwidth = fread(fid, 1, 'single');
				desired_upper_bandwidth = fread(fid, 1, 'single');

				% This tells us if a software 50/60 Hz notch filter was enabled during
				% the data acquisition.
				notch_filter_mode = fread(fid, 1, 'int16');
				notch_filter_frequency = 0;
				if (notch_filter_mode == 1)
					notch_filter_frequency = 50;
				elseif (notch_filter_mode == 2)
					notch_filter_frequency = 60;
				end

				desired_impedance_test_frequency = fread(fid, 1, 'single');
				actual_impedance_test_frequency = fread(fid, 1, 'single');

				% Place notes in data strucure
				notes = struct( ...
					'note1', TetrodeRecording.ReadQString(fid), ...
					'note2', TetrodeRecording.ReadQString(fid), ...
					'note3', TetrodeRecording.ReadQString(fid) );

				% If data file is from GUI v1.1 or later, see if temperature sensor data
				% was saved.
				num_temp_sensor_channels = 0;
				if ((data_file_main_version_number == 1 && data_file_secondary_version_number >= 1) ...
					|| (data_file_main_version_number > 1))
					num_temp_sensor_channels = fread(fid, 1, 'int16');
				end

				% If data file is from GUI v1.3 or later, load eval board mode.
				eval_board_mode = 0;
				if ((data_file_main_version_number == 1 && data_file_secondary_version_number >= 3) ...
					|| (data_file_main_version_number > 1))
					eval_board_mode = fread(fid, 1, 'int16');
				end

				% If data file is from v2.0 or later (Intan Recording Controller),
				% load name of digital reference channel.
				if (data_file_main_version_number > 1)
					objTemp(iFile).ReferenceChannel = TetrodeRecording.ReadQString(fid);
                end

				% Place frequency-related information in data structure.
				frequency_parameters = struct( ...
					'AmplifierSampleRate', sample_rate, ...
					'AuxInputDampleRate', sample_rate / 4, ...
					'SupplyVoltageSampleRate', sample_rate / num_samples_per_data_block, ...
					'BoardADCSampleRate', sample_rate, ...
					'BoardDigInSampleRate', sample_rate, ...
					'DesiredDSPCutoffFrequency', desired_dsp_cutoff_frequency, ...
					'ActualDspCutoffFrequency', actual_dsp_cutoff_frequency, ...
					'DSPEnabled', dsp_enabled, ...
					'DesiredLowerBandwidth', desired_lower_bandwidth, ...
					'ActualLowerBandwidth', actual_lower_bandwidth, ...
					'DesiredUpperBandwidth', desired_upper_bandwidth, ...
					'ActualUpperBandwidth', actual_upper_bandwidth, ...
					'NotchFilterFrequency', notch_filter_frequency, ...
					'DesiredImpedanceTestFrequency', desired_impedance_test_frequency, ...
					'ActualImpedanceTestFrequency', actual_impedance_test_frequency );

				% Define data structure for spike trigger settings.
				spike_trigger_struct = struct( ...
					'VoltageTriggerMode', {}, ...
					'VoltageThreshold', {}, ...
					'DigitalTriggerChannel', {}, ...
					'DigitalEdgePolarity', {} );

				% Define data structure for data channels.
				channel_struct = struct( ...
					'NativeChannelName', {}, ...
					'CustomChannelName', {}, ...
					'NativeOrder', {}, ...
					'CustomOrder', {}, ...
					'BoardStream', {}, ...
					'ChipChannel', {}, ...
					'PortName', {}, ...
					'PortPrefix', {}, ...
					'PortNumber', {}, ...
					'ElectrodeImpedanceMagnitude', {}, ...
					'ElectrodeImpedancePhase', {} );

				new_channel = struct(channel_struct);

				% Create structure arrays for each type of data channel.
				objTemp(iFile).Amplifier.Channels = struct(channel_struct);
				objTemp(iFile).BoardDigIn.Channels = struct(channel_struct);
				objTemp(iFile).BoardADC.Channels = struct(channel_struct);

				amplifier_index = 1;
				aux_input_index = 1;
				supply_voltage_index = 1;
				board_adc_index = 1;
				board_dig_in_index = 1;
				board_dig_out_index = 1;

				% Read signal summary from data file header.
				number_of_signal_groups = fread(fid, 1, 'int16');

				for signal_group = 1:number_of_signal_groups
					signal_group_name = TetrodeRecording.ReadQString(fid);
					signal_group_prefix = TetrodeRecording.ReadQString(fid);
					signal_group_enabled = fread(fid, 1, 'int16');
					signal_group_num_channels = fread(fid, 1, 'int16');
					signal_group_num_amp_channels = fread(fid, 1, 'int16');

					if (signal_group_num_channels > 0 && signal_group_enabled > 0)
						new_channel(1).PortName = signal_group_name;
						new_channel(1).PortPrefix = signal_group_prefix;
						new_channel(1).PortNumber = signal_group;
						for signal_channel = 1:signal_group_num_channels
							new_channel(1).NativeChannelName = TetrodeRecording.ReadQString(fid);
							new_channel(1).CustomChannelName = TetrodeRecording.ReadQString(fid);
							new_channel(1).NativeOrder = fread(fid, 1, 'int16');
							new_channel(1).CustomOrder = fread(fid, 1, 'int16');
							signal_type = fread(fid, 1, 'int16');
							channel_enabled = fread(fid, 1, 'int16');
							new_channel(1).ChipChannel = fread(fid, 1, 'int16');
							new_channel(1).BoardStream = fread(fid, 1, 'int16');
							fread(fid, 4, 'int16');
							% new_trigger_channel(1).VoltageTriggerMode = fread(fid, 1, 'int16');
							% new_trigger_channel(1).VoltageThreshold = fread(fid, 1, 'int16');
							% new_trigger_channel(1).DigitalTriggerChannel = fread(fid, 1, 'int16');
							% new_trigger_channel(1).DigitalEdgePolarity = fread(fid, 1, 'int16');
							new_channel(1).ElectrodeImpedanceMagnitude = fread(fid, 1, 'single');
							new_channel(1).ElectrodeImpedancePhase = fread(fid, 1, 'single');
							
							if (channel_enabled)
								switch (signal_type)
									case 0
										objTemp(iFile).Amplifier.Channels(amplifier_index) = new_channel;
										amplifier_index = amplifier_index + 1;
									case 1
										aux_input_index = aux_input_index + 1;
									case 2
										supply_voltage_index = supply_voltage_index + 1;
									case 3
										objTemp(iFile).BoardADC.Channels(board_adc_index) = new_channel;
										board_adc_index = board_adc_index + 1;
									case 4
										objTemp(iFile).BoardDigIn.Channels(board_dig_in_index) = new_channel;
										board_dig_in_index = board_dig_in_index + 1;
									case 5
										board_dig_out_index = board_dig_out_index + 1;
									otherwise
										error('Unknown channel type');
								end
							end
							
						end
					end
				end

				% Summarize contents of data file.
				num_amplifier_channels = amplifier_index - 1;
				num_aux_input_channels = aux_input_index - 1;
				num_supply_voltage_channels = supply_voltage_index - 1;
				num_board_adc_channels = board_adc_index - 1;
				num_board_dig_in_channels = board_dig_in_index - 1;
				num_board_dig_out_channels = board_dig_out_index - 1;

				% Determine how many samples the data file contains.

				% Each data block contains num_samples_per_data_block amplifier samples.
				bytes_per_block = num_samples_per_data_block * 4;  % timestamp data
				bytes_per_block = bytes_per_block + num_samples_per_data_block * 2 * num_amplifier_channels;
				% Auxiliary inputs are sampled 4x slower than amplifiers
				bytes_per_block = bytes_per_block + (num_samples_per_data_block / 4) * 2 * num_aux_input_channels;
				% Supply voltage is sampled once per data block
				bytes_per_block = bytes_per_block + 1 * 2 * num_supply_voltage_channels;
				% Board analog inputs are sampled at same rate as amplifiers
				bytes_per_block = bytes_per_block + num_samples_per_data_block * 2 * num_board_adc_channels;
				% Board digital inputs are sampled at same rate as amplifiers
				if (num_board_dig_in_channels > 0)
					bytes_per_block = bytes_per_block + num_samples_per_data_block * 2;
				end
				% Board digital outputs are sampled at same rate as amplifiers
				if (num_board_dig_out_channels > 0)
					bytes_per_block = bytes_per_block + num_samples_per_data_block * 2;
				end
				% Temp sensor is sampled once per data block
				if (num_temp_sensor_channels > 0)
					bytes_per_block = bytes_per_block + 1 * 2 * num_temp_sensor_channels; 
				end

				% How many data blocks remain in this file?
				data_present = 0;
				bytes_remaining = filesize - ftell(fid);
				if (bytes_remaining > 0)
					data_present = 1;
				end

				num_data_blocks = bytes_remaining / bytes_per_block;

				num_amplifier_samples = num_samples_per_data_block * num_data_blocks;
				num_aux_input_samples = (num_samples_per_data_block / 4) * num_data_blocks;
				num_supply_voltage_samples = 1 * num_data_blocks;
				num_board_adc_samples = num_samples_per_data_block * num_data_blocks;
				num_board_dig_in_samples = num_samples_per_data_block * num_data_blocks;
				num_board_dig_out_samples = num_samples_per_data_block * num_data_blocks;

				if (data_present)
					% Pre-allocate memory for data.
					objTemp(iFile).Amplifier.Timestamps = zeros(1, num_amplifier_samples);
					objTemp(iFile).Amplifier.Data = zeros(num_amplifier_channels, num_amplifier_samples);
					objTemp(iFile).BoardDigIn.Data = zeros(num_board_dig_in_channels, num_board_dig_in_samples);
					objTemp(iFile).BoardADC.Data = zeros(num_board_adc_channels, num_board_adc_samples);
					board_dig_in_raw = zeros(1, num_board_dig_in_samples);
					board_dig_out_raw = zeros(1, num_board_dig_out_samples);

					% Read sampled data from file.
					tic, TetrodeRecording.TTS(['		Reading file ', num2str(iFile), '/', num2str(length(files)), ' (''', files{iFile},''')...']);

					amplifier_index = 1;
					aux_input_index = 1;
					supply_voltage_index = 1;
					board_adc_index = 1;
					board_dig_in_index = 1;
					board_dig_out_index = 1;

					print_increment = 10;
					percent_done = print_increment;
					for i=1:num_data_blocks
						% In version 1.2, we moved from saving timestamps as unsigned
						% integeters to signed integers to accomidate negative (adjusted)
						% timestamps for pretrigger data.
						if ((data_file_main_version_number == 1 && data_file_secondary_version_number >= 2) ...
						|| (data_file_main_version_number > 1))
							objTemp(iFile).Amplifier.Timestamps(amplifier_index:(amplifier_index + num_samples_per_data_block - 1)) = fread(fid, num_samples_per_data_block, 'int32');
						else
							objTemp(iFile).Amplifier.Timestamps(amplifier_index:(amplifier_index + num_samples_per_data_block - 1)) = fread(fid, num_samples_per_data_block, 'uint32');
						end
						if (num_amplifier_channels > 0)
							objTemp(iFile).Amplifier.Data(:, amplifier_index:(amplifier_index + num_samples_per_data_block - 1)) = fread(fid, [num_samples_per_data_block, num_amplifier_channels], 'uint16')';
						end
						if (num_aux_input_channels > 0)
							fread(fid, [(num_samples_per_data_block / 4), num_aux_input_channels], 'uint16')';
						end
						if (num_supply_voltage_channels > 0)
							fread(fid, [1, num_supply_voltage_channels], 'uint16')';
						end
						if (num_temp_sensor_channels > 0)
							fread(fid, [1, num_temp_sensor_channels], 'int16')';
						end
						if (num_board_adc_channels > 0)
							objTemp(iFile).BoardADC.Data(:, board_adc_index:(board_adc_index + num_samples_per_data_block - 1)) = fread(fid, [num_samples_per_data_block, num_board_adc_channels], 'uint16')';
						end
						if (num_board_dig_in_channels > 0)
							board_dig_in_raw(board_dig_in_index:(board_dig_in_index + num_samples_per_data_block - 1)) = fread(fid, num_samples_per_data_block, 'uint16');
						end
						if (num_board_dig_out_channels > 0)
							% board_dig_out_raw(board_dig_out_index:(board_dig_out_index + num_samples_per_data_block - 1)) = fread(fid, num_samples_per_data_block, 'uint16');
							fread(fid, num_samples_per_data_block, 'uint16');
						end

						amplifier_index = amplifier_index + num_samples_per_data_block;
						aux_input_index = aux_input_index + (num_samples_per_data_block / 4);
						supply_voltage_index = supply_voltage_index + 1;
						board_adc_index = board_adc_index + num_samples_per_data_block;
						board_dig_in_index = board_dig_in_index + num_samples_per_data_block;
						board_dig_out_index = board_dig_out_index + num_samples_per_data_block;

						fraction_done = 100 * (i / num_data_blocks);
						if (fraction_done >= percent_done)
							% TetrodeRecording.TTS('\t%d%% done...\n', percent_done);
							percent_done = percent_done + print_increment;
						end
					end

					% Make sure we have read exactly the right amount of data.
					bytes_remaining = filesize - ftell(fid);
					if (bytes_remaining ~= 0)
						error('Error: End of file not reached.');
					end
				end

				% Close data file.
				fclose(fid);

				if (data_present)
					% Extract digital input channels to separate variables.
                    if readDigital
					    for i=1:num_board_dig_in_channels
						    mask = 2^(objTemp(iFile).BoardDigIn.Channels(i).NativeOrder) * ones(size(board_dig_in_raw));
						    objTemp(iFile).BoardDigIn.Data(i, :) = (bitand(board_dig_in_raw, mask) > 0);
                        end
                    else
                        objTemp(iFile).BoardDigIn = [];
                    end

					% Scale voltage levels appropriately.
					objTemp(iFile).Amplifier.Data = 0.195 * (objTemp(iFile).Amplifier.Data - 32768); % units = microvolts
					if (eval_board_mode == 1)
						objTemp(iFile).BoardADC.Data = 152.59e-6 * (objTemp(iFile).BoardADC.Data - 32768); % units = volts
					elseif (eval_board_mode == 13) % Intan Recording Controller
						objTemp(iFile).BoardADC.Data = 312.5e-6 * (objTemp(iFile).BoardADC.Data - 32768); % units = volts    
					else
						objTemp(iFile).BoardADC.Data = 50.354e-6 * objTemp(iFile).BoardADC.Data; % units = volts
					end
					% Scale time steps (units = seconds).
					objTemp(iFile).Amplifier.Timestamps = objTemp(iFile).Amplifier.Timestamps / sample_rate;
					objTemp(iFile).BoardDigIn.Timestamps = objTemp(iFile).Amplifier.Timestamps;
					objTemp(iFile).BoardADC.Timestamps = objTemp(iFile).Amplifier.Timestamps;

                    % Subtract median
                    if subtractMedian
                        objTemp(iFile).Amplifier.Data = objTemp(iFile).Amplifier.Data - median(objTemp(iFile).Amplifier.Data, 1, 'omitnan');
                    end

                    if subtractMean
                        objTemp(iFile).Amplifier.Data = objTemp(iFile).Amplifier.Data - mean(objTemp(iFile).Amplifier.Data, 1, 'omitnan');
                    end

                    % Keep only the requested channels
                    if ~isempty(channels)
                        selChannels = ismember(1 + [objTemp(iFile).Amplifier.Channels.NativeOrder], channels);
                        objTemp(iFile).Amplifier.Data = objTemp(iFile).Amplifier.Data(selChannels, :);
                    end
				end
				TetrodeRecording.TTS(['Done(', num2str(toc, '%.2f'), ' seconds).\n'])
			end

			% Count number of samples in all files
			obj.Amplifier.NumSamples = 0;
			obj.BoardDigIn.NumSamples = 0;
			obj.BoardADC.NumSamples = 0;
			for iFile = 1:length(files)
				obj.Amplifier.NumSamples = obj.Amplifier.NumSamples + size(objTemp(iFile).Amplifier.Timestamps, 2);
				obj.BoardDigIn.NumSamples = obj.BoardDigIn.NumSamples + size(objTemp(iFile).BoardDigIn.Timestamps, 2);
				obj.BoardADC.NumSamples = obj.BoardADC.NumSamples + size(objTemp(iFile).BoardADC.Timestamps, 2);
			end

			% Combine files
			tic, TetrodeRecording.TTS('	Concatenating data...');

			obj.Notes = notes;
			obj.FrequencyParameters = frequency_parameters;
            
            obj.Amplifier.Channels = objTemp(1).Amplifier.Channels;
            nChannels = max([objTemp(1).Amplifier.Channels.NativeOrder]) + 1;
            if readDigital
                obj.BoardDigIn.Channels = objTemp(1).BoardDigIn.Channels;
            end
            if readAnalog
                obj.BoardADC.Channels = objTemp(1).BoardADC.Channels;
            end
            % Find common channels in all files, some files may have more
            % channels than others, we will only keep channels that exist
            % in all files
            for iFile = 2:length(objTemp)
                [~, ia, ~] = intersect([obj.Amplifier.Channels.NativeOrder], [objTemp(iFile).Amplifier.Channels.NativeOrder]);
                obj.Amplifier.Channels = obj.Amplifier.Channels(ia);
                nChannels = max(nChannels, max([objTemp(iFile).Amplifier.Channels.NativeOrder]) + 1);
            end

            if ~isempty(channels)
                nChannels = length(channels);
            end
            
			obj.Amplifier.Timestamps = zeros(1, obj.Amplifier.NumSamples);
			obj.Amplifier.Data = zeros(nChannels, obj.Amplifier.NumSamples);
            if ~isempty(channels)
                selChannels = ismember(1 + [objTemp(iFile).Amplifier.Channels.NativeOrder], channels);
                obj.Amplifier.Channels = obj.Amplifier.Channels(selChannels);
            end
            if readDigital
			    obj.BoardDigIn.Timestamps = zeros(1, obj.BoardDigIn.NumSamples);
			    obj.BoardDigIn.Data = zeros(length(obj.BoardDigIn.Channels), obj.BoardDigIn.NumSamples);
            end
            if readAnalog
			    obj.BoardADC.Timestamps = zeros(1, obj.BoardADC.NumSamples);
			    obj.BoardADC.Data = zeros(length(obj.BoardADC.Channels), obj.BoardADC.NumSamples);
            end

			iSample.Amplifier = 0;
            if readDigital
			    iSample.BoardDigIn = 0;
            end
            if readAnalog
			    iSample.BoardADC = 0;
            end
			for iFile = 1:length(files)
				obj.Amplifier.Timestamps(1, iSample.Amplifier + 1:iSample.Amplifier + size(objTemp(iFile).Amplifier.Timestamps, 2)) = objTemp(iFile).Amplifier.Timestamps;
                if isempty(channels)
                    [~, ia, ib] = intersect(1:nChannels, [objTemp(iFile).Amplifier.Channels.NativeOrder] + 1);
				    obj.Amplifier.Data(ia, iSample.Amplifier + 1:iSample.Amplifier + size(objTemp(iFile).Amplifier.Timestamps, 2)) = objTemp(iFile).Amplifier.Data(ib, :);
                else
				    obj.Amplifier.Data(:, iSample.Amplifier + 1:iSample.Amplifier + size(objTemp(iFile).Amplifier.Timestamps, 2)) = objTemp(iFile).Amplifier.Data;
                end
                if readDigital
				    obj.BoardDigIn.Timestamps(1, iSample.BoardDigIn + 1:iSample.BoardDigIn + size(objTemp(iFile).BoardDigIn.Timestamps, 2)) = objTemp(iFile).BoardDigIn.Timestamps;
				    obj.BoardDigIn.Data(:, iSample.BoardDigIn + 1:iSample.BoardDigIn + size(objTemp(iFile).BoardDigIn.Timestamps, 2)) = objTemp(iFile).BoardDigIn.Data;
                end
                if readAnalog
				    obj.BoardADC.Timestamps(1, iSample.BoardADC + 1:iSample.BoardADC + size(objTemp(iFile).BoardADC.Timestamps, 2)) = objTemp(iFile).BoardADC.Timestamps;
				    obj.BoardADC.Data(:, iSample.BoardADC + 1:iSample.BoardADC + size(objTemp(iFile).BoardADC.Timestamps, 2)) = objTemp(iFile).BoardADC.Data;
                end

				iSample.Amplifier = iSample.Amplifier + size(objTemp(iFile).Amplifier.Timestamps, 2);
                if readDigital
				    iSample.BoardDigIn = iSample.BoardDigIn + size(objTemp(iFile).BoardDigIn.Timestamps, 2);
                end
                if readAnalog
				    iSample.BoardADC = iSample.BoardADC + size(objTemp(iFile).BoardADC.Timestamps, 2);
                end
            end
			TetrodeRecording.TTS(['Done(', num2str(toc, '%.2f'), ' seconds).\n'])
        end
        
        % Returns true if end of file reached
        function eof = ReadIMEC(obj, varargin)
            p = inputParser();
            p.addParameter('Channels', 1:384, @isnumeric);
            p.addParameter('TimeWindow', [], @isnumeric);
            p.addParameter('ReadMode', 'preallocate', @(x) ismember(x, {'simple', 'append', 'preallocate'}));
            p.parse(varargin{:})
            channels = p.Results.Channels;
            timeWindow = p.Results.TimeWindow;
            readMode = p.Results.ReadMode;

            meta = obj.ReadNeuropixelMeta();

            % First, read IMEC
            nChannelsInFile = str2double(meta.imec.nSavedChans);
            assert(nChannelsInFile==385) % 384 neural, 1 digital where bit 6 (7 in MATLAB) is sync
            assert(isequal(channels, 1:384), 'Channel skipping is not implemented.')
            nSamplesInFile = str2double(meta.imec.fileSizeBytes) / (2*nChannelsInFile);
            sampleRate = str2double(meta.imec.imSampRate);
            obj.IMEC.SampleRate = sampleRate;
            obj.IMEC.NumSamplesInFile = nSamplesInFile;

            fid = fopen(fullfile(obj.Path.imec, obj.Files.imec), 'rb');
            if isempty(timeWindow)
                nSamplesToSkip = 0;
                nSamplesToRead = nSamplesInFile;
            else
                nSamplesToSkip = max(floor(timeWindow(1)*sampleRate), 0);
                nSamplesToRead = floor(timeWindow(2)*sampleRate) - floor(timeWindow(1)*sampleRate);
                nSamplesToRead = min(nSamplesToRead, nSamplesInFile - nSamplesToSkip);
            end
            eof = nSamplesToSkip + nSamplesToRead >= nSamplesInFile;

            % Read data
            tTic = tic();
            fseek(fid, nSamplesToSkip*2*nChannelsInFile, 'bof');
            obj.Amplifier.Data = fread(fid, [nChannelsInFile, nSamplesToRead], 'int16=>double');
            fclose(fid);
            timeElapsed = toc(tTic);
            fprintf(1, 'Read %.1f seconds of data (%i->%i = %i samples, %.3f MB) of data in %.1f seconds.\n', nSamplesToRead/sampleRate, nSamplesToSkip + 1, nSamplesToSkip + nSamplesToRead, nSamplesToRead, nSamplesToRead*nChannelsInFile*2/1024/1024, timeElapsed);

            if isfield(obj.IMEC, 'NumSamplesRead')
                obj.IMEC.NumSamplesRead = obj.IMEC.NumSamplesRead + nSamplesToRead;
            else
                obj.IMEC.NumSamplesRead = nSamplesToRead;
            end
            obj.IMEC.NumSamplesToSkip = nSamplesToSkip;

            obj.FrequencyParameters.AmplifierSampleRate = sampleRate; % For compatibility

            % Extract the digital sync channel
            if strcmpi(readMode, 'preallocate') && (~isfield(obj.IMEC, 'Data') || isempty(obj.IMEC.Data))
                obj.IMEC.Data = zeros(1, nSamplesInFile, 'logical');
                obj.IMEC.Timestamps = (0:nSamplesInFile-1) / sampleRate;
            end
            if strcmpi(readMode, 'preallocate')
                obj.IMEC.Data(:, nSamplesToSkip+1 : nSamplesToSkip+nSamplesToRead) = logical(bitget(obj.Amplifier.Data(end, :), 6+1, 'int16'));
            elseif strcmpi(readMode, 'append') && isfield(obj.IMEC, 'Data')
                obj.IMEC.Data = [obj.IMEC.Data, logical(bitget(obj.Amplifier.Data(end, :), 6+1, 'int16'))];
                obj.IMEC.Timestamps = [obj.IMEC.Timestamps, ((0:nSamplesToRead-1) + nSamplesToSkip) / sampleRate];
            else
                obj.IMEC.Data = logical(bitget(obj.Amplifier.Data(end, :), 6+1, 'int16'));
                obj.IMEC.Timestamps = ((0:nSamplesToRead-1) + nSamplesToSkip) / sampleRate;
            end

            obj.Amplifier.Data = obj.Amplifier.Data(1:end-1, :);
            % Do gain correction, bandpass filtering and common median referencing
            tTic = tic();
            obj.Amplifier.Data = SGLX_readMeta.GainCorrectIM(obj.Amplifier.Data, channels, meta.imec)*1e6;
            [B, A] = butter(2, [250, 7500]/(sampleRate/2));
            obj.Amplifier.Data = filter(B, A, obj.Amplifier.Data')';
            obj.Amplifier.Data = obj.Amplifier.Data - median(obj.Amplifier.Data, 1);
            timeElapsed = toc(tTic);
            fprintf(1, 'Filtered and CARed in %.2f seconds.\n', timeElapsed)
            obj.Amplifier.Timestamps = (nSamplesToSkip:nSamplesToSkip+nSamplesToRead-1)./sampleRate; % First sample timestamp is set to zero.
            obj.Amplifier.SampleIndexOffset = nSamplesToSkip;
            obj.Amplifier.Meta = meta.imec;
        end

        function eof = ReadNIDQ(obj, varargin)
            p = inputParser();
            p.addParameter('TimeWindow', [], @isnumeric)
            p.addParameter('ReadMode', 'simple', @(x) ismember(x, {'simple', 'append', 'preallocate'}))
            p.parse(varargin{:})
            timeWindow = p.Results.TimeWindow;
            readMode = p.Results.ReadMode;

            meta = obj.ReadNeuropixelMeta();

            % Then, read NIDAQ
            nChannelsInFile = str2double(meta.nidq.nSavedChans); % 1 to end-1: analog (int16), end: all digital channels (as one int16)
%             assert(nChannelsInFile==3) % 1:2 analog, 3 digital
            nSamplesInFile = str2double(meta.nidq.fileSizeBytes) / (2*nChannelsInFile);
            sampleRate = str2double(meta.nidq.niSampRate);
            obj.NIDQ.SampleRate = sampleRate;
            obj.NIDQ.NumSamplesInFile = nSamplesInFile;

            tTic = tic();
            fid = fopen(fullfile(obj.Path.nidq, obj.Files.nidq), 'rb');
            if isempty(timeWindow)
                nSamplesToSkip = 0;
                nSamplesToRead = nSamplesInFile;
            else
                nSamplesToSkip = max(floor(timeWindow(1)*sampleRate), 0);
                nSamplesToRead = floor(timeWindow(2)*sampleRate) - floor(timeWindow(1)*sampleRate);
                nSamplesToRead = min(nSamplesToRead, nSamplesInFile - nSamplesToSkip);
            end
            eof = nSamplesToSkip + nSamplesToRead >= nSamplesInFile;

            if strcmpi(readMode, 'preallocate') && (~isfield(obj.NIDQ, 'Data') || isempty(obj.NIDQ.Data))
                obj.NIDQ.Data = zeros(nChannelsInFile, nSamplesInFile, 'int16');
                obj.NIDQ.Timestamps = (0:nSamplesInFile-1) / sampleRate;
            end

            fseek(fid, nSamplesToSkip*2*nChannelsInFile, 'bof');
            % SGLX_readMeta.GainCorrectNI(fread(fid, [nChannelsInFile, nSamplesToRead], 'int16=>int16'), 1:2, meta.nidq);
            if strcmpi(readMode, 'preallocate')
                obj.NIDQ.Data(:, nSamplesToSkip+1 : nSamplesToSkip+nSamplesToRead) = fread(fid, [nChannelsInFile, nSamplesToRead], 'int16=>int16');
            elseif strcmpi(readMode, 'append') && isfield(obj.NIDQ, 'Data')
                obj.NIDQ.Data = [obj.NIDQ.Data, fread(fid, [nChannelsInFile, nSamplesToRead], 'int16=>int16')];
                obj.NIDQ.Timestamps = [obj.NIDQ.Timestamps, ((0:nSamplesToRead-1) + nSamplesToSkip) / sampleRate];
            else
                obj.NIDQ.Data = fread(fid, [nChannelsInFile, nSamplesToRead], 'int16=>int16');
                obj.NIDQ.Timestamps = ((0:nSamplesToRead-1) + nSamplesToSkip) / sampleRate;
            end
            fclose(fid);
            timeElapsed = toc(tTic);
            fprintf(1, 'Read %.1f seconds of data (%i->%i = %i samples, %.3f MB) of data in %.1f seconds.\n', nSamplesToRead/sampleRate, nSamplesToSkip + 1, nSamplesToSkip + nSamplesToRead, nSamplesToRead, nSamplesToRead*nChannelsInFile*2/1024/1024, timeElapsed);

            if isfield(obj.NIDQ, 'NumSamplesRead')
                obj.NIDQ.NumSamplesRead = obj.NIDQ.NumSamplesRead + nSamplesToRead;
            else
                obj.NIDQ.NumSamplesRead = nSamplesToRead;
            end            
        end

        % From SGLX_readMeta (https://github.com/jenniferColonell/SpikeGLX_Datafile_Tools)
        function meta = ReadNeuropixelMeta(obj)
            assert(isstruct(obj.Files) && isstruct(obj.Path))

            for instrument = ["imec", "nidq"]
                [~, name, ~] = fileparts(fullfile(obj.Path.(instrument), obj.Files.(instrument)));
                metaName = [name, '.meta'];
                fid = fopen(fullfile(obj.Path.(instrument), metaName), 'r');
                C = textscan(fid, '%[^=] = %[^\r\n]');
                fclose(fid);
                meta.(instrument) = struct();
                for i = 1:length(C{1})
                    tag = C{1}{i};
                    if tag(1) == '~'
                        tag = sprintf('%s', tag(2:end));
                    end
                    meta.(instrument).(tag) = C{2}{i};
                end
            end
        end

		% Used to preview a small portion of loaded data. Will remove used data from workspace.
		function TrimData(obj, numSamples)
			if ~isempty(obj.BoardDigIn)
				obj.BoardDigIn.NumSamples = numSamples;
				obj.BoardDigIn.Timestamps = obj.BoardDigIn.Timestamps(1:numSamples);
				obj.BoardDigIn.Data = obj.BoardDigIn.Data(:, 1:numSamples);
			end
			obj.Amplifier.NumSamples = numSamples;
			obj.Amplifier.Timestamps = obj.Amplifier.Timestamps(1:numSamples);
			obj.Amplifier.Data = obj.Amplifier.Data(:, 1:numSamples);
		end

		% Substract by 32 chn mean
		function SubstractMean(obj)
			dataMean = mean(obj.Amplifier.Data, 1, 'omitnan');
			obj.Amplifier.Data = obj.Amplifier.Data - dataMean;
		end

        function SubstractMedian(obj)
			dataMedian = median(obj.Amplifier.Data, 1, 'omitnan');
			obj.Amplifier.Data = obj.Amplifier.Data - dataMedian;
		end

		% Remove lick/press-transient by setting signal to zero
		function RemoveTransient(obj, digChannel, dilate, dilateSize)
			if nargin < 2
				digChannel = [1, 2]; % Default lick channel is 2 on intan board. This was used for Daisy1. Also do this for lever press (Chn 1)
			end
			if nargin < 3
				dilate = true;
			end
			if nargin < 4
				dilateSize = round(30*obj.FrequencyParameters.AmplifierSampleRate/1000); % By default, lick digital event is extended 15 ms to the left and right.
			end

			% Verify if digital input sample rate is identical to amplifier sample rate
			if obj.FrequencyParameters.AmplifierSampleRate ~= obj.FrequencyParameters.BoardDigInSampleRate
				error('Board digital input has a different sampling rate from amplifier. Aborted.');
			end

			tic, TetrodeRecording.TTS('	Removing lick/touch-related transients...');
			if dilate
				mask = false(1, obj.Amplifier.NumSamples);
				for thisChannel = digChannel
					thisChannel = find([obj.BoardDigIn.Channels.NativeOrder] == thisChannel);
					mask = mask | logical(movmean(obj.BoardDigIn.Data(thisChannel, :), dilateSize));
				end
			else
				for thisChannel = digChannel
					thisChannel = find([obj.BoardDigIn.Channels.NativeOrder] == thisChannel);
					mask = logical(obj.BoardDigIn.Data(thisChannel, :));
				end
			end

			obj.Amplifier.Data(:, mask) = 0;
			TetrodeRecording.TTS(['Done(', num2str(toc, '%.2f'), ' seconds).\n'])
		end

		% Expand waveform window, fill unavailable data with NaN
		function varargout = GetWaveforms(obj, channel, waveformWindow, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addRequired(p, 'WaveformWindow', @(x) isnumeric(x) && length(x) == 2);
			addOptional(p, 'Index', NaN, @isnumeric);
			addParameter(p, 'IndexType', 'SampleIndex', @ischar);
			parse(p, channel, waveformWindow, varargin{:});
			channel 		= p.Results.Channel;
			waveformWindow 	= p.Results.WaveformWindow;
			index 			= p.Results.Index;
			indexType 		= p.Results.IndexType;

			if length(index) == 1 && isnan(index)
				index = obj.Spikes(channel).SampleIndex;
				indexType = 'SampleIndex';
			end

			switch indexType
				case 'SampleIndex'
					sampleIndex = index;
					% Only interpolate if sample index in non-integer
					if sum(rem(sampleIndex, 1) == 0) == length(sampleIndex)
						timestamps = obj.Amplifier.Timestamps(sampleIndex);
					else
						timestamps = interp1(1:length(obj.Amplifier.Timestamps), obj.Amplifier.Timestamps, sampleIndex, 'linear');
					end
				case 'Timestamps'
					% Always interpolate if input index in timestamps. This will always be slower.
					timestamps = index;
					sampleIndex = interp1(obj.Amplifier.Timestamps, 1:length(obj.Amplifier.Timestamps), timestamps, 'linear');
				otherwise
					error(['Unrecognized index type: ''', indexType, ''', must be ''SampleIndex'' or ''Timestamps''.'])
			end

			sampleRate = obj.FrequencyParameters.AmplifierSampleRate/1000;
			t = [flip(0:-1/sampleRate:waveformWindow(1)), 1/sampleRate:1/sampleRate:waveformWindow(2)];
			waveforms = NaN(length(sampleIndex), length(t));
			i = sampleRate*t;
			for iWaveform = 1:length(sampleIndex)
				iQuery = sampleIndex(iWaveform) + i;
				if (sum(rem(iQuery, 1) == 0) == length(iQuery)) && min(iQuery) > 0 && max(iQuery) <= size(obj.Amplifier.Data, 2)
					% waveforms(iWaveform, :) = obj.Amplifier.Data(obj.MapChannel_TetrodeToRecorded(channel), iQuery);
					waveforms(iWaveform, :) = obj.Amplifier.Data(channel, iQuery);
				else
					% waveforms(iWaveform, :) = interp1(1:size(obj.Amplifier.Data, 2), double(obj.Amplifier.Data(obj.MapChannel_TetrodeToRecorded(channel), :)), iQuery, 'pchip', NaN);
					waveforms(iWaveform, :) = interp1(1:size(obj.Amplifier.Data, 2), double(obj.Amplifier.Data(channel, :)), iQuery, 'pchip', NaN);
				end
			end

			% Output
			varargout = {waveforms, t, timestamps, sampleIndex};
		end

		% Delete waveforms by sampleIndex/simpleIndex (and additionally by cluster if specified)
		function DeleteWaveforms(obj, channel, index, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addRequired(p, 'Index', @isnumeric);
			addParameter(p, 'IndexType', 'Default', @ischar);
			addParameter(p, 'Clusters', [], @isnumeric);
			parse(p, channel, index, varargin{:});
			channel 	= p.Results.Channel;
			index 		= p.Results.Index;
			indexType	= p.Results.IndexType;
			clusters	= p.Results.Clusters;

			switch lower(indexType)
				case 'default'
					selected = find(ismember(1:length(obj.Spikes(channel).SampleIndex), index));
				case 'sampleindex'
					selected = find(ismember(obj.Spikes(channel).SampleIndex, index));
				case 'threshold'
					selected = find(obj.Spikes(channel).SampleIndex <= index);
			end
			if ~isempty(clusters)
				classes = obj.Spikes(channel).Cluster.Classes(selected);
				selected = selected(ismember(classes, clusters));
			end

			% Discard unwanted clusters
			obj.Spikes(channel).Waveforms(selected, :) = [];
			obj.Spikes(channel).Timestamps(selected) = [];
			obj.Spikes(channel).SampleIndex(selected) = [];
			obj.Spikes(channel).Feature.Coeff(selected, :) = [];
			obj.Spikes(channel).Cluster.Classes(selected) = [];

			% Remove empty clusters and consolidate cluster number
			if length(unique(obj.Spikes(channel).Cluster.Classes)) < max(obj.Spikes(channel).Cluster.Classes)
				obj.ClusterMerge(channel, num2cell(unique(obj.Spikes(channel).Cluster.Classes)));
			end
		end

		% Detect spike by simple thresholding
		function SpikeDetect(obj, channels, varargin)
			p = inputParser;
			addRequired(p, 'Channels', @isnumeric);
			addParameter(p, 'NumSigmas', 4, @isnumeric); % Spike detection threshold = (this*sigma*direction). Sigma is estimated noise standard deviation.
			addParameter(p, 'NumSigmasReturn', [], @isnumeric); % [] to disable. Waveform must return to this*sigma*direction after crossing threshold, helps remove noisy periods with non-zero baseline.
			addParameter(p, 'NumSigmasReject', [], @isnumeric); % [] to disable. Reject huge waveforms that exceed this many sigmas in either direction
			addParameter(p, 'Direction', 'negative', @ischar);
			addParameter(p, 'WaveformWindow', [-0.35, 0.35], @isnumeric);
			addParameter(p, 'Append', false, @islogical);
            addParameter(p, 'MaxMicroVolts', Inf, @isnumeric);
            addParameter(p, 'MinThresholdMicroVolts', 0, @isnumeric);
            addParameter(p, 'MaxThresholdMicroVolts', Inf, @isnumeric);
            addParameter(p, 'UseClampedThresholdInsteadOfSigma', true, @islogical);
            parse(p, channels, varargin{:});
			channels 		= p.Results.Channels;
			numSigmas 		= p.Results.NumSigmas;
			numSigmasReturn = p.Results.NumSigmasReturn;
			numSigmasReject = p.Results.NumSigmasReject;
			directionMode 	= p.Results.Direction;
			waveformWindow 	= p.Results.WaveformWindow;
			append 			= p.Results.Append;
			maxMicroVolts 	= p.Results.MaxMicroVolts;
            minThreshold    = p.Results.MinThresholdMicroVolts;
            maxThreshold    = p.Results.MaxThresholdMicroVolts;
            useClampedThresholdInsteadOfSigma = p.Results.UseClampedThresholdInsteadOfSigma;

			sampleRate = obj.FrequencyParameters.AmplifierSampleRate/1000;

            lineLength = 0;
			for iChannel = channels
                cleanedSignal = abs(nonzeros(obj.Amplifier.Data(iChannel, :)));
                cleanedSignal = cleanedSignal(cleanedSignal <= maxMicroVolts);
				sigma = median(cleanedSignal, 'all', 'omitnan')/0.6745;
				threshold = max(minThreshold, numSigmas*sigma);
                threshold = min(maxThreshold, threshold);
                thresholdReturn = numSigmasReturn*sigma;
                thresholdReject = numSigmasReject*sigma;
                if useClampedThresholdInsteadOfSigma
                    if ~isempty(thresholdReturn)
                        thresholdReturn = threshold * numSigmasReturn / numSigmas;
                    end
                    if ~isempty(thresholdReject)
                        thresholdReject = threshold * numSigmasReject / numSigmas;
                    end
                end

				switch lower(directionMode)
					case 'negative'
						direction = -1;
					case 'positive'
						direction = 1;
					case 'auto'
						direction = sign(median(obj.Amplifier.Data(iChannel, abs(obj.Amplifier.Data(iChannel, :)) > 1.5*threshold))); % Check if spikes are positive or negative
					otherwise
						error(['Unrecognized spike detection mode ''', directionMode, '''.'])
                end
                tTic = tic();
				
				% Find spikes
				[~, sampleIndex] = findpeaks(double(direction*obj.Amplifier.Data(iChannel, :)), 'MinPeakHeight', threshold, 'MinPeakProminence', threshold);

				% Extract waveforms
				[waveforms, t] = obj.GetWaveforms(iChannel, waveformWindow, sampleIndex, 'IndexType', 'SampleIndex');

				% Align waveforms to peak
				numWaveforms = size(waveforms, 1);
				i = sampleRate*t;
				[~, maxIndex] = max(direction*waveforms, [], 2);
				alignmentShift = i(maxIndex);
				[waveforms, t, timestamps, sampleIndex] = obj.GetWaveforms(iChannel, waveformWindow, sampleIndex + alignmentShift, 'IndexType', 'SampleIndex');

				% Reject waveforms that do not return to a certain level after crossing threshold
				if ~isempty(numSigmasReturn)
					if direction > 0
						selected = min(waveforms(:, t > 0), [], 2) <= thresholdReturn;
					else
						selected = max(waveforms(:, t > 0), [], 2) >= -thresholdReturn;
					end
					waveforms = waveforms(selected, :);
					timestamps = timestamps(selected);
					sampleIndex = sampleIndex(selected);
				end

				% Reject waveforms that exceed a threshold
				if ~isempty(numSigmasReject)
					selected = max(abs(waveforms), [], 2) < abs(thresholdReject) | max(abs(waveforms), [], 2) < maxMicroVolts;
					waveforms = waveforms(selected, :);
					timestamps = timestamps(selected);
					sampleIndex = sampleIndex(selected);
				end

				% Double data so we can do divisions and stuff
				waveforms = double(waveforms);

				% Store data
				if ~append
					obj.Spikes(iChannel).Channel = iChannel;

                    if strcmpi(obj.System, 'neuropixel')
					    obj.Spikes(iChannel).SampleIndex = sampleIndex + obj.IMEC.NumSamplesToSkip;
                    else
					    obj.Spikes(iChannel).SampleIndex = sampleIndex;
                    end
					obj.Spikes(iChannel).Timestamps = timestamps;
					obj.Spikes(iChannel).Waveforms = waveforms;

					obj.Spikes(iChannel).WaveformTimestamps = t;
					obj.Spikes(iChannel).WaveformWindow = waveformWindow;
					obj.Spikes(iChannel).Threshold.NumSigmas = numSigmas;
					obj.Spikes(iChannel).Threshold.NumSigmasReturn = numSigmasReturn;
					obj.Spikes(iChannel).Threshold.NumSigmasReject = numSigmasReject;
					obj.Spikes(iChannel).Threshold.Threshold = direction*threshold;
					obj.Spikes(iChannel).Threshold.ThresholdReturn = direction*thresholdReturn;
					obj.Spikes(iChannel).Threshold.ThresholdReject = [abs(thresholdReject); -abs(thresholdReject)];
					obj.Spikes(iChannel).Threshold.Direction = directionMode;
                else
                    if strcmpi(obj.System, 'neuropixel')
					    obj.Spikes(iChannel).SampleIndex = [obj.Spikes(iChannel).SampleIndex, sampleIndex + obj.IMEC.NumSamplesToSkip];
                    else
					    obj.Spikes(iChannel).SampleIndex = [obj.Spikes(iChannel).SampleIndex, sampleIndex + length(obj.DigitalEvents.Timestamps)];
                    end
					obj.Spikes(iChannel).Timestamps = [obj.Spikes(iChannel).Timestamps, timestamps];
					obj.Spikes(iChannel).Waveforms = [obj.Spikes(iChannel).Waveforms; waveforms];
					obj.Spikes(iChannel).Threshold.Threshold = [obj.Spikes(iChannel).Threshold.Threshold, direction*threshold];
					obj.Spikes(iChannel).Threshold.ThresholdReturn = [obj.Spikes(iChannel).Threshold.ThresholdReturn, direction*thresholdReturn];
					obj.Spikes(iChannel).Threshold.ThresholdReject = [obj.Spikes(iChannel).Threshold.ThresholdReject, [abs(thresholdReject); -abs(thresholdReject)]];
                end

                fprintf(repmat('\b', 1, lineLength))
                lineLength = fprintf('\tDetecting spikes: Channel %i (%s=%g%s=%.2f)...%i waveforms (%.2f seconds).\n', iChannel, char(952), numSigmas, char(963), direction*threshold, numWaveforms, toc(tTic));
			end
            fprintf(repmat('\b', 1, lineLength))
		end

		function GetAnalogData(obj, varargin)
			p = inputParser;
			addParameter(p, 'ChannelLabels', {}, @(x) iscell(x) || ischar(x)); %e.g. {'AccelerometerX', 4; 'AccelerometerY', 2; 'AccelerometerZ', 3}
			addParameter(p, 'Append', false, @islogical);
			parse(p, varargin{:});
			channelLabels 	= p.Results.ChannelLabels;
			append 			= p.Results.Append;

			if ischar(channelLabels) && strcmpi(channelLabels, 'auto')
				channelLabels = transpose([{obj.BoardADC.Channels.CustomChannelName}; num2cell(1:length(obj.BoardADC.Channels))]);
			end

			if isempty(channelLabels)
				obj.AnalogIn.ChannelNames = {};
				obj.AnalogIn.Data = [];
				obj.AnalogIn.Timestamps = [];
				return
			end

			channels = cell2mat(channelLabels(:, 2));
			channelNames = channelLabels(:, 1);

			if append
				obj.AnalogIn.Data = [obj.AnalogIn.Data, obj.BoardADC.Data(channels, :)];
				obj.AnalogIn.Timestamps = [obj.AnalogIn.Timestamps, obj.BoardADC.Timestamps];
			else
				obj.AnalogIn.ChannelNames = channelNames;
				obj.AnalogIn.Data = obj.BoardADC.Data(channels, :);
				obj.AnalogIn.Timestamps = obj.BoardADC.Timestamps;
			end
		end

		function GetDigitalData(obj, varargin)
			p = inputParser;
			addParameter(p, 'ChannelLabels', {}, @(x) iscell(x) || ischar(x)); % {'Cue', 4; 'Press', 2; 'Lick', 3; 'Reward', 5}
			addParameter(p, 'Append', false, @islogical);
			parse(p, varargin{:});
			channelLabels 	= p.Results.ChannelLabels;
			append 			= p.Results.Append;

			if ischar(channelLabels) && strcmpi(channelLabels, 'auto')
				channelLabels = transpose([{obj.BoardDigIn.Channels.CustomChannelName}; num2cell(1:length(obj.BoardDigIn.Channels))]);
			end

			if isempty(channelLabels)
				obj.DigitalEvents.ChannelNames = {};
				obj.DigitalEvents.Data = [];
				obj.DigitalEvents.Timestamps = [];
				return
			end

			channels = cell2mat(channelLabels(:, 2));
			channelNames = channelLabels(:, 1);

			if append
				obj.DigitalEvents.Data = [obj.DigitalEvents.Data, sparse(obj.BoardDigIn.Data(channels, :))];
				obj.DigitalEvents.Timestamps = [obj.DigitalEvents.Timestamps, obj.BoardDigIn.Timestamps];
			else
				obj.DigitalEvents.ChannelNames = channelNames;
				obj.DigitalEvents.Data = sparse(obj.BoardDigIn.Data(channels, :));
				obj.DigitalEvents.Timestamps = obj.BoardDigIn.Timestamps;
			end
		end

		function GetDigitalEvents(obj, clearCache)
			if nargin < 2
				clearCache = false;
            end

			% Get digital signals
			channelNames = obj.DigitalEvents.ChannelNames;
			if isempty(channelNames)
				return
			end

			tic, TetrodeRecording.TTS('	Extracting digital events...');

			for iChannel = 1:length(channelNames)
				[obj.DigitalEvents.([channelNames{iChannel}, 'On']), obj.DigitalEvents.([channelNames{iChannel}, 'Off'])] = TetrodeRecording.FindEdges(obj.DigitalEvents.Data(iChannel, :), obj.DigitalEvents.Timestamps);
			end
			
			if clearCache
				obj.DigitalEvents.Timestamps = [];
				obj.DigitalEvents.Data = [];
			end

			TetrodeRecording.TTS(['Done(', num2str(toc, '%.2f'), ' seconds).\n'])
		end

		function ReadChannelMapFromPreview(obj)
			% Check if ptr file exists
            if contains(obj.Path, 'NEUROBIOLOGY SHARED\')
                obj.Path = strrep(obj.Path, 'NEUROBIOLOGY SHARED\', '');
            end
			ptrFile = sprintf('%s..\\SpikeSort\\ptr_%s.mat', obj.Path, obj.GetExpName());
			ptr = dir(ptrFile);
            if isempty(ptr)
			    ptrFile = sprintf('%s..\\..\\SpikeSort\\ptr_%s.mat', obj.Path, obj.GetExpName());
			    ptr = dir(ptrFile);
            end
            
            if ~isempty(ptr)
                S = load(ptrFile);
                ptr = S.tr;

                obj.ChannelMap = ptr.ChannelMap;
                obj.SelectedChannels = ptr.SelectedChannels;
            else
                warning('Cannot find ptr file %s', ptrFile)
%                 obj.ChannelMap = [];
%                 obj.SelectedChannels = [];
            end
            
		end

        function ClearCache(obj, varargin)
            p = inputParser();
            p.addParameter('Amplifier', true, @islogical);
            p.addParameter('BoardDigIn', true, @islogical);
            p.addParameter('BoardADC', true, @islogical);
            p.addParameter('Spikes', false, @islogical);
            p.parse(varargin{:});

            if p.Results.Amplifier
			    obj.Amplifier = [];
            end
            if p.Results.BoardDigIn
			    obj.BoardDigIn = [];
            end
            if p.Results.BoardADC
			    obj.BoardADC = [];
            end
            if p.Results.Spikes
                obj.Spikes = [];
            end
			mem = memory();
			TetrodeRecording.TTS(['Cached data cleared. System memory: ', num2str(round(mem.MemUsedMATLAB/1024^2)), ' MB used (', num2str(round(mem.MemAvailableAllArrays/1024^2)), ' MB available).\n']);
		end

		% SpikeSort: PCA & Cluster
		function SpikeSort(obj, channels, varargin)
			p = inputParser;
			addRequired(p, 'Channels', @isnumeric);
			addParameter(p, 'Dimension', 10, @isnumeric);
			addParameter(p, 'FeatureMethod', 'WaveletTransform', @ischar);
			addParameter(p, 'WaveformWindow', [], @isnumeric);
			addParameter(p, 'ClusterMethod', 'gaussian', @ischar);
			addParameter(p, 'NumClusters', 3, @isnumeric);
			addParameter(p, 'Verbose', true, @islogical);
			parse(p, channels, varargin{:});
			channels = p.Results.Channels;
			dimension = p.Results.Dimension;
			featureMethod = p.Results.FeatureMethod;
			waveformWindow = p.Results.WaveformWindow;
			clusterMethod = p.Results.ClusterMethod;
			numClusters = p.Results.NumClusters;
            verbose = p.Results.Verbose;

			if isempty(channels)
				channels = [obj.Spikes.Channel];
			end

			obj.RemoveNaNs(channels, Verbose=verbose);
			obj.FeatureExtract(channels, 'WaveformWindow', waveformWindow, 'Method', featureMethod, 'Dimension', dimension, 'Verbose', verbose);
			obj.Cluster(channels, 'Method', clusterMethod, 'NumClusters', numClusters, 'Verbose', verbose);
        end

        function SpikeClusterAutoReorder(obj, channels, varargin)
            p = inputParser;
            p.addRequired('Channels', @isnumeric);
            p.addOptional('SortBy', 'range', @(x) ischar(x) && ismember(x, {'range', 'maxabs', 'snr'})); % range: max(mean)-min(mean), maxabs: max(abs(mean)), snr: maxabs / std
            p.addOptional('SortOrder', 'descend', @(x) ischar(x) && ismember(x, {'descend', 'ascend'}));
            p.addOptional('Verbose', true, @islogical)
            p.parse(channels, varargin{:});
            channels = p.Results.Channels;
            
            if isempty(channels)
                channels = [obj.Spikes.Channel];
            end
            
            for channel = channels
                if length(obj.Spikes) < channel || isempty(obj.Spikes(channel).Cluster)
                    continue
                end
                clusters = unique(obj.Spikes(channel).Cluster.Classes);
                stats = NaN(length(clusters), 1);
                for cluster = clusters
                    sourceStats = obj.SpikeClusterSummary(channel, cluster);
                    switch lower(p.Results.SortBy)
                        case 'range'
                            stats(cluster) = max(sourceStats.mean) - min(sourceStats.mean);
                        case 'maxabs'
                            stats(cluster) = max(abs(sourceStats.mean));
                        case 'snr'
                            stats(cluster) = max(max(abs(sourceStats.prct95 ./ sourceStats.std)), max(abs(sourceStats.prct5 ./ sourceStats.std)));
                    end
                end
                [~, I] = sort(stats, p.Results.SortOrder);
                if p.Results.Verbose
                    fprintf(1, sprintf('Reordering spike clusters in channel %i, new order: [%s]...', channel, num2str(I(:)')))
                end
                if ~isequal(I, 1:length(I))
                    obj.SpikeClusterReorder(channel, I);
                    if p.Results.Verbose
                        fprintf(1, 'Done.\n')
                    end
                else
                    if p.Results.Verbose
                        fprintf(1, 'Identical thus skipped.\n')
                    end
                end
            end
        end

        function SpikeClusterReorder(obj, channel, newOrder)
            assert(length(newOrder) == max(newOrder));
            oldClasses = obj.Spikes(channel).Cluster.Classes;
            newClasses = zeros(size(oldClasses));
            for iNewClass = 1:length(newOrder)
                iOldClass = newOrder(iNewClass);
                newClasses(oldClasses == iOldClass) = iNewClass;
            end
            obj.Spikes(channel).Cluster.Classes = newClasses;
        end
        
        function stats = SpikeClusterSummary(obj, channel, cluster)
            inCluster = obj.Spikes(channel).Cluster.Classes == cluster;
            
            assert(any(inCluster), 'Cluster %i is empty.', cluster)
            
            waveforms = obj.Spikes(channel).Waveforms(inCluster, :);
            stats.mean = mean(waveforms, 1);
            stats.std = std(waveforms, 0, 1);
            stats.prct5 = prctile(waveforms, 5, 1);
            stats.prct95 = prctile(waveforms, 95, 1);
        end
        
        % Garlic peeling to keep splitting and removing low firing rate
        % clusters (i.e. artifcacts), until all clusters are high firing.
        % This works if we assume that a real unit (or a real unit + a
        % noise unit) will just be split down the middle by kmeans, yielding
        % two high-firning clusters
        function IterativeArtifactRemoval(obj, channels, varargin)
            p = inputParser();
            p.addRequired('Channels', @isnumeric);
            p.addParameter('MinSpikeRate', 1, @isnumeric);
            p.addParameter('KIterative', 4, @isnumeric);
            p.addParameter('KFinal', 2, @isnumeric);
            p.addParameter('MaxIters', 5, @isnumeric);
			p.addParameter('DimensionIterative', 3, @isnumeric);
			p.addParameter('DimensionFinal', 10, @isnumeric);
			p.addParameter('FeatureMethod', 'PCA', @ischar);
			p.addParameter('WaveformWindow', [], @isnumeric);
			p.addParameter('ClusterMethod', 'kmeans', @ischar);

            p.parse(channels, varargin{:})
            channels = p.Results.Channels;
            minSpikeRate = p.Results.MinSpikeRate;
            kIterative = p.Results.KIterative;
            kFinal = p.Results.KFinal;
            maxIters = p.Results.MaxIters;
			dimensionIterative = p.Results.DimensionIterative;
			dimensionFinal = p.Results.DimensionFinal;
			featureMethod = p.Results.FeatureMethod;
			waveformWindow = p.Results.WaveformWindow;
			clusterMethod = p.Results.ClusterMethod;
            
            if isempty(channels)
                channels = [obj.Spikes.Channel];
            end
            for iChannel = channels(:)'
                culledClusters = NaN;
                iters = 0;
                tTic = tic();
                while ~isempty(culledClusters) && iters < maxIters
                    obj.SpikeSort(iChannel, Dimension=dimensionIterative, FeatureMethod=featureMethod, WaveformWindow=waveformWindow, ClusterMethod=clusterMethod, NumClusters=kIterative, Verbose=false);
                    culledClusters = obj.SpikeCullLowSpikeRateClusters(iChannel, MinSpikeRate=minSpikeRate);
                    iters = iters + 1;
                end
                obj.SpikeSort(iChannel, Dimension=dimensionFinal, FeatureMethod=featureMethod, WaveformWindow=waveformWindow, ClusterMethod=clusterMethod, NumClusters=kFinal, Verbose=false);
                fprintf('IterativeArtifactRemoval: Channel %i done after %i iterations (%.2fs)\n', iChannel, iters, toc(tTic));
            
                obj.SpikeClusterAutoReorder(iChannel, 'range', 'descend', Verbose=false);
            end            
        end

        % Blank out periods with photoelectric effect (usually laser on/off [0, 0.5] ms)
        function SpikeCullPhotoelectric(obj, channels, varargin)
            p = inputParser();
            p.addRequired('Channels', @isnumeric);
            p.addOptional('Duration', 0.5e-3, @isnumeric);
            p.addParameter('DigitalEventNames', ["StimOn", "StimOff"], @isstring)
            p.parse(channels, varargin{:});
            channels = p.Results.Channels;
            duration = p.Results.Duration;
            digitalEventNames = p.Results.DigitalEventNames;

            if isempty(channels)
                channels = [obj.Spikes.Channels];
            end

            events = [];
            for den = digitalEventNames
                events = [events, obj.DigitalEvents.(den)];
            end
            for iChn = channels(:)'
                toCull = false(length(obj.Spikes(iChn).Timestamps), 1);
                for t0 = events
                    [a, b] = isin(obj.Spikes(iChn).Timestamps, [t0, t0+duration], false, true);
                    toCull(a:b) = true;
                end
                obj.Spikes(iChn).SampleIndex(toCull) = [];
                obj.Spikes(iChn).Timestamps(toCull) = [];
                obj.Spikes(iChn).Waveforms(toCull, :) = [];
                if isfield(obj.Spikes(iChn), 'Feature') && isfield(obj.Spikes(iChn).Feature, 'Coeff')
                    obj.Spikes(iChn).Feature.Coeff(toCull, :) = [];
                end
                if isfield(obj.Spikes(iChn), 'Cluster') && isfield(obj.Spikes(iChn).Cluster, 'Classes')
                    obj.Spikes(iChn).Cluster.Classes(toCull) = [];
                end
                fprintf(1, 'Culled %i photoelectric waveforms within %g ms of %i stim events from chn %i\n', nnz(toCull), duration*1e3, length(events), iChn);                
            end
        end

        function SpikeCullHighVoltage(obj, channels, threshold)
            p = inputParser();
			p.addRequired('Channels', @isnumeric); % Default to all
			p.addRequired('Threshold', @isnumeric); % Threshold in microvolts
            p.parse(channels, threshold);
			channels = p.Results.Channels;
			threshold = p.Results.Threshold;

            if isempty(channels)
                channels = [obj.Spikes.Channel];
            end

            if isempty(threshold) || isnan(threshold)
                return
            end

            for iChn = channels(:)'
                toCull = max(abs(obj.Spikes(iChn).Waveforms), [], 2) > threshold;
                obj.Spikes(iChn).SampleIndex(toCull) = [];
                obj.Spikes(iChn).Timestamps(toCull) = [];
                obj.Spikes(iChn).Waveforms(toCull, :) = [];
                obj.Spikes(iChn).Feature.Coeff(toCull, :) = [];
                obj.Spikes(iChn).Cluster.Classes(toCull) = [];       
                fprintf(1, 'Culled %i waveforms with peak magnitude > %.4f uV from chn %i\n', nnz(toCull), threshold, iChn);                
            end
        end

        function culledClusters = SpikeCullLowSpikeRateClusters(obj, channels, varargin)
            p = inputParser();
            p.addRequired('Channels', @isnumeric);
            p.addParameter('MinSpikeRate', 0.5, @isnumeric);
            p.parse(channels, varargin{:});
            channels = p.Results.Channels;
            minSpikeRate = p.Results.MinSpikeRate;

            if isempty(channels)
                channels = [obj.Spikes.Channel];
            end

            culledClusters = cell(1, length(channels));
            for iChn = channels(:)'
                if length(obj.Spikes) < iChn || isempty(obj.Spikes(iChn).Timestamps)
                    culledClusters{iChn} = [];
                    continue
                end
                try
                    sessionLength = obj.AnalogIn.Timestamps(end); %obj.Spikes(iChn).Timestamps(end);
                catch
                    sessionLength = obj.DigitalEvents.Timestamps(end);
                end
                clusters = unique(obj.Spikes(iChn).Cluster.Classes);
                clustersToCull = [];
                for iCluster = clusters(:)'
                    spikeRate = nnz(obj.Spikes(iChn).Cluster.Classes == iCluster) / sessionLength;
                    if spikeRate < minSpikeRate
                        clustersToCull = [clustersToCull, iCluster];
                    end
                end

                if ~isempty(clustersToCull)
                    if isequal(sort(clustersToCull(:)), sort(clusters(:)))
				        for field = fieldnames(obj.Spikes)'
					        obj.Spikes(iChn).(field{1}) = [];
				        end                        
                    else
                        obj.ClusterRemove(iChn, clustersToCull);
                        fprintf('Removed clusters %s from Channel %i (spike rate < %g sp/s)\n', num2str(clustersToCull), iChn, minSpikeRate);
                    end
                end

                culledClusters{iChn} = clustersToCull;
            end

            if length(channels) == 1
                culledClusters = culledClusters{1};
            end
        end

        function SpikeCullLowISI(obj, channels, varargin)
			p = inputParser;
			addRequired(p, 'Channels', @isnumeric); % Default to all
			addParameter(p, 'Clusters', [], @isnumeric); % Default to all, clustered will be combined in ISI analysis
			addParameter(p, 'MinISI', 0.001, @isnumeric); % Min allowed ISI (ms). After culling, spikes will have ISI >= minISI.
			parse(p, channels, varargin{:});
			channels = p.Results.Channels;
			clusters = p.Results.Clusters;
			minISI = p.Results.MinISI;

            if isempty(channels)
                channels = [obj.Spikes.Channel];
            end

            for iChn = channels(:)'               
                if isempty(clusters)
                    thisClusters = 1:max(obj.Spikes(iChn).Cluster.Classes);
                else
                    thisClusters = clusters;
                end

                inSelClusters = ismember(obj.Spikes(iChn).Cluster.Classes, thisClusters);
                isi = [Inf, 1e3 * diff(obj.Spikes(iChn).Timestamps(inSelClusters))];
                
                % Delete related waveforms, timestamps, features, cluster
                % classes
                indicesInSelClusters = find(inSelClusters);
                toCull = indicesInSelClusters(isi < minISI);
                obj.Spikes(iChn).SampleIndex(toCull) = [];
                obj.Spikes(iChn).Timestamps(toCull) = [];
                obj.Spikes(iChn).Waveforms(toCull, :) = [];
                obj.Spikes(iChn).Feature.Coeff(toCull, :) = [];
                obj.Spikes(iChn).Cluster.Classes(toCull) = [];       
                
                fprintf(1, 'Culled %i waveforms with ISI < %.4f ms from chn %i cluster %i\n', length(toCull), minISI, iChn, thisClusters);
            end
        end
        
        function PlotISI(obj, channel, clusters)
            iChn = channel;
            hFigure = figure();
            for i = 1:length(clusters)
                iUnit = clusters(i);
                inSelClusters = obj.Spikes(iChn).Cluster.Classes == iUnit;
                isi = [Inf, 1e3 * diff(obj.Spikes(iChn).Timestamps(inSelClusters))];
                hAx = subplot(1, length(clusters) + 1, i);
                histogram(hAx, isi, 0:0.5:50)
                title(hAx, sprintf('ISI, Cluster %d', iUnit))
                xlabel('ms')
            end
            hAx = subplot(1, length(clusters) + 1, length(clusters) + 1);
            inSelClusters = ismember(obj.Spikes(iChn).Cluster.Classes, clusters);
            isi = [Inf, 1e3 * diff(obj.Spikes(iChn).Timestamps(inSelClusters))];
            histogram(hAx, isi, 0:0.5:50)
            title(hAx, 'ISI, Combined')
            xlabel('ms')
        end
        
        function RemoveNaNs(obj, channels, varargin)
            p = inputParser();
            p.addParameter('Verbose', true, @islogical)
            p.parse(varargin{:})
			for iChannel = channels
				if isempty(obj.Spikes(iChannel).Waveforms)
					continue
                end
				iWaveformToDiscard = any(isnan(obj.Spikes(iChannel).Waveforms), 2);
                if p.Results.Verbose
                    lineLength = fprintf('Removing %i spike waveforms containing NaNs from channel %i.\n', nnz(iWaveformToDiscard), iChannel);
                end
                if nnz(iWaveformToDiscard) > 0
				    obj.Spikes(iChannel).Waveforms(iWaveformToDiscard, :) = [];
				    obj.Spikes(iChannel).Timestamps(iWaveformToDiscard) = [];
				    obj.Spikes(iChannel).SampleIndex(iWaveformToDiscard) = [];
                end
%                 fprintf(repmat('\b', 1, lineLength))
            end
            if p.Results.Verbose
                fprintf('\n')
            end
		end

		function FeatureExtract(obj, channels, varargin)
			p = inputParser;
			addRequired(p, 'Channels', @isnumeric);
			addParameter(p, 'WaveformWindow', [], @isnumeric);
			addParameter(p, 'Method', 'WaveletTransform', @ischar);
			addParameter(p, 'WaveDecLevel', 4, @isnumeric);
			addParameter(p, 'Dimension', 10, @isnumeric);
			addParameter(p, 'Verbose', true, @islogical);
			parse(p, channels, varargin{:});
			channels = p.Results.Channels;
			waveformWindow = p.Results.WaveformWindow;
			method = p.Results.Method;
			waveDecLevel = p.Results.WaveDecLevel;
			dimension = p.Results.Dimension;
            verbose = p.Results.Verbose;

			switch lower(method)
				case 'wavelettransform'
					methodDisplayName = 'wavelet transform';
				case 'pca'
					methodDisplayName = 'PCA';
				otherwise
					error('Unrecognized feature extraction method.')
			end

            if verbose
			    tic, TetrodeRecording.TTS(['	Extracting waveform features (', methodDisplayName, '):\n']);
            end

			for iChannel = channels
				if isempty(obj.Spikes(iChannel).Waveforms)
					continue
				end

                if verbose
				    tic, TetrodeRecording.TTS(['		Channel ', num2str(iChannel), '...']);
                end

				obj.Spikes(iChannel).Feature.Method = method;

				if isempty(waveformWindow)
					thisWaveformWindow = obj.Spikes(iChannel).WaveformWindow;
				else
					thisWaveformWindow = waveformWindow;
				end
					
				switch lower(method)
					case 'wavelettransform'
						obj.Spikes(iChannel).Feature.Parameters = struct('Dimension', dimension, 'WaveformWindow', thisWaveformWindow, 'Level', waveDecLevel);
						[obj.Spikes(iChannel).Feature.Coeff, obj.Spikes(iChannel).Feature.Stats] = obj.WaveletTransform(iChannel, 'Level', waveDecLevel, 'WaveformWindow', thisWaveformWindow, 'Dimension', dimension);
					case 'pca'
						obj.Spikes(iChannel).Feature.Parameters = struct('Dimension', dimension, 'WaveformWindow', thisWaveformWindow);
						[obj.Spikes(iChannel).Feature.Coeff, obj.Spikes(iChannel).Feature.Stats] = obj.PCA(iChannel, 'WaveformWindow', thisWaveformWindow, 'Dimension', dimension);
				end

                if verbose
				    TetrodeRecording.TTS(['Done(', num2str(toc, '%.2f'), ' seconds).\n'])
                end
			end
		end

		function [coeff, stats] = PCA(obj, channel, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addParameter(p, 'WaveformWindow', [], @isnumeric);
			addParameter(p, 'Dimension', 10, @isnumeric);
			parse(p, channel, varargin{:});
			channel = p.Results.Channel;
			waveformWindow = p.Results.WaveformWindow;
			dimension = p.Results.Dimension;

			if isempty(waveformWindow)
				inWindow = true(size(obj.Spikes(channel).WaveformTimestamps));
			else
				inWindow = obj.Spikes(channel).WaveformTimestamps >= waveformWindow(1) & obj.Spikes(channel).WaveformTimestamps <= waveformWindow(2);
			end
			[stats, coeff] = pca(obj.Spikes(channel).Waveforms(:, inWindow));
			coeff = coeff(:, 1:dimension);
			stats = struct('Basis', stats(:, 1:dimension));
		end

		function [coeff, stats] = WaveletTransform(obj, channel, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addParameter(p, 'Level', 4, @isnumeric);
			addParameter(p, 'WaveformWindow', [], @isnumeric);
			addParameter(p, 'Dimension', 10, @isnumeric);
			parse(p, channel, varargin{:});
			channel 		= p.Results.Channel;
			level 			= p.Results.Level;
			waveformWindow 	= p.Results.WaveformWindow;
			dimension 		= p.Results.Dimension;

			if isempty(waveformWindow)
				inWindow = true(size(obj.Spikes(channel).WaveformTimestamps));
			else
				inWindow = obj.Spikes(channel).WaveformTimestamps >= waveformWindow(1) & obj.Spikes(channel).WaveformTimestamps <= waveformWindow(2);
			end

			% Wavelet transform
			numWaveforms = length(obj.Spikes(channel).Timestamps);
			waveformLength = sum(inWindow);
			coeff = zeros(numWaveforms, waveformLength);
			for iWaveform = 1:numWaveforms
				[c, ~] = wavedec(obj.Spikes(channel).Waveforms(iWaveform, inWindow), level, 'haar');	% Haar wavelet decomposition
				coeff(iWaveform, :) = c(1:waveformLength);
			end

			% Select informative coefficients via KS test. 10 coefficients with largest deviation from normality are selected.
			ksstat = zeros(1, waveformLength);
			for iCoeff = 1:waveformLength
				thisCoeff = coeff(:, iCoeff);
				% Discard outliers (3 sigma)
				thisCoeff = thisCoeff(thisCoeff > mean(thisCoeff) - 3*std(thisCoeff) & thisCoeff < mean(thisCoeff) + 3*std(thisCoeff));

				if (sum(thisCoeff == 0) ~= length(thisCoeff)) && length(thisCoeff) > dimension
					[~, ~, ksstat(iCoeff)] = kstest((thisCoeff - mean(thisCoeff))./std(thisCoeff)); % Check normality for each coefficient
				else
					ksstat(iCoeff) = 0;
				end
			end
			% Pick 10 least 'normal' coefficients (largest ksstat)
			[~, I] = sort(ksstat, 'descend');
			I = I(1:min(dimension, waveformLength));
			coeff = coeff(:, I);
			stats = struct('ksstat', ksstat(I));
		end

		function Cluster(obj, channels, varargin)
			p = inputParser;
			addRequired(p, 'Channels', @isnumeric);
			addParameter(p, 'Method', 'kmeans', @ischar);
			addParameter(p, 'Dimension', [], @isnumeric);
			addParameter(p, 'Clusters', [], @isnumeric);
			addParameter(p, 'NumClusters', [], @isnumeric);
			addParameter(p, 'Verbose', true, @islogical);
			parse(p, channels, varargin{:});
			channels = p.Results.Channels;
			method = p.Results.Method;
			dimension = p.Results.Dimension;
			clusters = p.Results.Clusters;
			numClusters = p.Results.NumClusters;
            verbose = p.Results.Verbose;

			switch lower(method)
				case 'kmeans'
					methodDisplayName = 'k-means';
				case 'gaussian'
					methodDisplayName = 'Gaussian mixture model';
				case 'spc'
					methodDisplayName = 'superparamagnetic';
				otherwise
					error('Unrecognized clustering method. Must be ''kmeans'', ''gaussian'', or ''SPC''.')			
            end			
            if verbose
			    tic, TetrodeRecording.TTS(['	Clustering (', methodDisplayName, '):\n']);
            end
			for iChannel = channels
				numWaveforms = size(obj.Spikes(iChannel).Waveforms, 1);

				if numWaveforms == 0
					continue
				end

				if isempty(clusters)
					selected = true(1, numWaveforms);
				else
					selected = ismember(obj.Spikes(iChannel).Cluster.Classes, clusters);
				end

				if isempty(dimension) || dimension > size(obj.Spikes(iChannel).Feature.Coeff, 2)
					thisDimension = size(obj.Spikes(iChannel).Feature.Coeff, 2);
				else
					thisDimension = dimension;
				end
				obj.Spikes(iChannel).Cluster.Method = method;
				if isempty(obj.Spikes(iChannel).Waveforms)
					continue
                end
                if verbose
				    tic, TetrodeRecording.TTS(['		Channel ', num2str(iChannel), '...']);
                end
				switch lower(method)
					case 'kmeans'
						[classesSelected, obj.Spikes(iChannel).Cluster.Stats] = obj.KMeans(iChannel, 'NumClusters', numClusters, 'Dimension', thisDimension, 'SelectedWaveforms', selected);
					case 'gaussian'
						gm = fitgmdist(obj.Spikes(iChannel).Feature.Coeff(selected, 1:thisDimension), numClusters, 'RegularizationValue', 0.001);
						classesSelected = cluster(gm, obj.Spikes(iChannel).Feature.Coeff(selected, 1:thisDimension));
					case 'spc'
						[classesSelected, obj.Spikes(iChannel).Cluster.Stats] = obj.SPC(iChannel, 'Dimension', thisDimension, 'SelectedWaveforms', selected);
				end

				if nnz(selected) ~= numWaveforms
					classesUntouched = obj.Spikes(iChannel).Cluster.Classes(~selected);
					numClassesTotal = length(unique(classesUntouched)) + length(unique(classesSelected));
					map = setdiff(1:numClassesTotal, classesUntouched);
					classesSelectedCopy = classesSelected;
					for iClass = unique(classesSelectedCopy)'
						classesSelected(classesSelectedCopy == iClass) = map(iClass);
					end
				end
				obj.Spikes(iChannel).Cluster.Classes(selected) = classesSelected;

                if verbose
				    TetrodeRecording.TTS(['Done(', num2str(toc, '%.2f'), ' seconds).\n'])
                end
			end
		end

		% kmeans clustering
		function varargout = KMeans(obj, channel, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addParameter(p, 'Dimension', [], @isnumeric);
			addParameter(p, 'NumClusters', [], @isnumeric);
			addParameter(p, 'MaxNumClusters', 5, @isnumeric);
			addParameter(p, 'SelectedWaveforms', [], @(x) (islogical(x) | isnumeric(x)));
			parse(p, channel, varargin{:});
			channel 			= p.Results.Channel;
			dimension 			= p.Results.Dimension;
			numClusters			= p.Results.NumClusters;
			maxNumClusters 		= p.Results.MaxNumClusters;
			selectedWaveforms	= p.Results.SelectedWaveforms;

			feature = obj.Spikes(channel).Feature.Coeff;

			if isempty(selectedWaveforms)
				selectedWaveforms = true(1, size(feature, 1));
			end
			if isempty(dimension) || dimension > size(feature, 2)
				dimension = size(feature, 2);
			end

			feature = feature(selectedWaveforms, 1:dimension);

			warning('off')

			if isempty(numClusters)
				stats = evalclusters(feature, 'kmeans', 'CalinskiHarabasz', 'KList', 2:maxNumClusters);
				numClusters = stats.OptimalK;
			else
				stats = [];
			end
			classes = kmeans(feature, numClusters, 'Replicates', 10);

			warning('on')
			varargout = {classes, stats};
		end

		% Superparamagnetic clustering
		function varargout = SPC(obj, channel, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addParameter(p, 'Dimension', [], @isnumeric);
			addParameter(p, 'MinTemp', 0, @isnumeric);
			addParameter(p, 'MaxTemp', 0.251, @isnumeric);
			addParameter(p, 'TempStep', 0.01, @isnumeric);
			addParameter(p, 'NumSteps', 3, @isnumeric);
			addParameter(p, 'SWCycles', 100, @isnumeric);
			addParameter(p, 'KNearestNeighbours', 11, @isnumeric);
			addParameter(p, 'MinClusterSize', NaN, @isnumeric);
			addParameter(p, 'MinClusterSizeRatio', 0.0015, @isnumeric);
			addParameter(p, 'MaxNumClusters', 13, @isnumeric);
			addParameter(p, 'MaxNumWaveforms', 40000, @isnumeric); % If too many spikes use template matching for extra spikes
			addParameter(p, 'SelectedWaveforms', [], @(x) (islogical(x) | isnumeric(x)));
			parse(p, channel, varargin{:});
			channel 			= p.Results.Channel;
			dimension 			= p.Results.Dimension;
			minTemp 			= p.Results.MinTemp;
			maxTemp 			= p.Results.MaxTemp;
			tempStep 			= p.Results.TempStep;
			numSteps 			= p.Results.NumSteps;
			minClusterSize 		= p.Results.MinClusterSize;
			minClusterSizeRatio = p.Results.MinClusterSizeRatio;
			maxNumClusters 		= p.Results.MaxNumClusters;
			maxNumWaveforms		= p.Results.MaxNumWaveforms;
			selectedWaveforms	= p.Results.SelectedWaveforms;

			feature = obj.Spikes(channel).Feature.Coeff;
			if isempty(selectedWaveforms)
				selectedWaveforms = true(1, size(feature, 1));
			end
			feature = feature(selectedWaveforms, :);
			waveforms = obj.Spikes(channel).Waveforms(selectedWaveforms, :);
			numWaveforms = size(feature, 1);

			if numWaveforms > maxNumWaveforms
				templateMatching = true;
			else
				templateMatching = false;
			end

			if templateMatching
				indicesSPC = randperm(numWaveforms, maxNumWaveforms);
				indicesTemplateMatching = setdiff(1:numWaveforms, indicesSPC);
				featureSPC = feature(indicesSPC, :);
				waveformsSPC = waveforms(indicesSPC, :);
				waveformsTemplateMatching = waveforms(indicesTemplateMatching, :);
			else
				featureSPC = feature;
			end

			if isnan(minClusterSize)
				minClusterSize = round(size(featureSPC, 1)*minClusterSizeRatio);
			end

			if isempty(dimension) || dimension > size(feature, 2)
				dimension = size(feature, 2);
			end

			fileIn = 'temp_in';
			fileOut = 'temp_out';
			save(fileIn, 'featureSPC', '-ascii');

			classesSPC = [];
			clu = [];
			tree = [];

			temps = minTemp:tempStep:maxTemp;
			for iTemp = 1:numSteps:length(temps)
				thisMinTemp = temps(iTemp);
				thisMaxTemp = temps(min(length(temps), iTemp + numSteps - 1));
				fid = fopen(sprintf('%s.run', fileOut), 'wt');
				fprintf(fid, 'NumberOfPoints: %s\n', num2str(size(featureSPC, 1)));
				fprintf(fid, 'DataFile: %s\n', fileIn);
				fprintf(fid, 'OutFile: %s\n', fileOut);
				fprintf(fid, 'Dimensions: %s\n', num2str(dimension));
				fprintf(fid, 'MinTemp: %s\n', num2str(thisMinTemp));
				fprintf(fid, 'MaxTemp: %s\n', num2str(thisMaxTemp));
				fprintf(fid, 'TempStep: %s\n', num2str(tempStep));
				fprintf(fid, 'SWCycles: %s\n', num2str(p.Results.SWCycles));
				fprintf(fid, 'KNearestNeighbours: %s\n', num2str(p.Results.KNearestNeighbours));
				fprintf(fid, 'MSTree|\n');
				fprintf(fid, 'DirectedGrowth|\n');
				fprintf(fid, 'SaveSuscept|\n');
				fprintf(fid, 'WriteLables|\n');
				fprintf(fid, 'WriteCorFile~\n');
				fclose(fid);

				[status,result] = dos(sprintf('"%s" %s.run', which('cluster_64.exe'), fileOut));

				clu = [clu; load([fileOut, '.dg_01.lab'])];
				tree = [tree; load([fileOut, '.dg_01'])];

				delete([fileOut, '.dg_01.lab'])
				delete([fileOut, '.dg_01'])
				delete([fileOut, '.run']);
				delete([fileOut, '*.mag']);
				delete([fileOut, '*.edges']);
				delete([fileOut, '*.param']);
				delete([fileOut, '*.knn']);

				% Find proper temperature (when the 4 biggest clusters no longer significantly increase in size)
				if size(tree, 1) > 1
					dSizeCluster = diff(tree(:, 5:8));
					stable = [false; sum(dSizeCluster <= minClusterSize, 2) == 4];
					if nnz(stable) > 0
						classesSPC = clu(find(stable, 1), 3:end);
						break
					end
				end
			end

			delete(fileIn);

			for iCluster = 1:max(classesSPC)
				if nnz(classesSPC == iCluster) < minClusterSize
					classesSPC(classesSPC == iCluster) = 0;
				end
			end

			classesSPC = classesSPC + 1;
			classesSPC = classesSPC';

			if templateMatching
				% Build templates
				templates = zeros(length(unique(classesSPC)), size(waveformsSPC, 2));
				for iCluster = 1:max(classesSPC)
					templates(iCluster, :) = mean(waveformsSPC(classesSPC == iCluster, :), 1);
				end

				% Match to template via corr
				nearestIndex = knnsearch(waveformsSPC, waveformsTemplateMatching, 'k', 1);
				classesTemplateMatching = classesSPC(nearestIndex);

				classes = zeros(numWaveforms, 1);
				classes(indicesSPC) = classesSPC;
				classes(indicesTemplateMatching) = classesTemplateMatching;
			else
				classes = classesSPC;
			end

			% Output
			stats = struct('Classes', clu, 'ClusterSizes', tree, 'MinClusterSize', minClusterSize, 'BestTempIndex', find(stable, 1), 'IndicesSPC', indicesSPC, 'IndicesTemplateMatching', indicesTemplateMatching);
			varargout = {classes, stats};			
		end

		function ClusterMerge(obj, channel, mergeList, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addRequired(p, 'MergeList', @iscell);
			parse(p, channel, mergeList, varargin{:});
			channel = p.Results.Channel;
			mergeList = p.Results.MergeList;

			newCluster = NaN(size(obj.Spikes(channel).Cluster.Classes));
			for iNewCluster = 1:length(mergeList)
				newCluster(ismember(obj.Spikes(channel).Cluster.Classes, mergeList{iNewCluster})) = iNewCluster;
			end
			obj.Spikes(channel).Cluster.Classes = newCluster;
		end

		function ClusterRemove(obj, channel, discardList, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addRequired(p, 'DiscardList', @isnumeric);
			parse(p, channel, discardList, varargin{:});
			channel = p.Results.Channel;
			discardList = p.Results.DiscardList;

			% Discard unwanted clusters
			iWaveformToDiscard = ismember(obj.Spikes(channel).Cluster.Classes, discardList);
			obj.Spikes(channel).Waveforms(iWaveformToDiscard, :) = [];
			obj.Spikes(channel).Timestamps(iWaveformToDiscard) = [];
			obj.Spikes(channel).SampleIndex(iWaveformToDiscard) = [];
			obj.Spikes(channel).Feature.Coeff(iWaveformToDiscard, :) = [];
			obj.Spikes(channel).Cluster.Classes(iWaveformToDiscard) = [];

			% Renumber clusters from 1 to numClusters
			obj.ClusterMerge(channel, num2cell(unique(obj.Spikes(channel).Cluster.Classes)));
		end

		function ClusterDecimate(obj, channel, cluster, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addRequired(p, 'Cluster', @isnumeric);
			addOptional(p, 'LuckyNumber', 10, @isnumeric);
			parse(p, channel, cluster, varargin{:});
			channel = p.Results.Channel;
			cluster = p.Results.Cluster;
			luckyNumber = p.Results.LuckyNumber;

			inCluster = find(obj.Spikes(channel).Cluster.Classes == cluster);
			notInLuck = inCluster(~ismember(1:length(inCluster), 1:luckyNumber:length(inCluster)));

			obj.Spikes(channel).SampleIndex(notInLuck) 			= [];
			obj.Spikes(channel).Timestamps(notInLuck) 			= [];
			obj.Spikes(channel).Waveforms(notInLuck, :) 		= [];
			obj.Spikes(channel).Feature.Coeff(notInLuck, :)		= [];
			obj.Spikes(channel).Cluster.Classes(notInLuck) 		= [];
		end

		function PlotWaveforms(obj, channel, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addOptional(p, 'NumWaveforms', 50, @isnumeric);
			addParameter(p, 'Clusters', [], @isnumeric);
			addParameter(p, 'SelectedCluster', [], @isnumeric);
			addParameter(p, 'ReferenceCluster', [], @isnumeric);
			addParameter(p, 'YLim', [], @(x) isnumeric(x) || ischar(x));
			addParameter(p, 'FrameRate', 0, @isnumeric);
			addParameter(p, 'MaxShown', 500, @isnumeric);
			addParameter(p, 'WaveformWindow', [], @isnumeric);
			addParameter(p, 'SelectedSampleIndex', [], @isnumeric);
			addParameter(p, 'FeatureAxisLim', [], @isnumeric);
			addParameter(p, 'Polygon', [], @isnumeric);
			addParameter(p, 'PlotMean', false, @islogical);
			addParameter(p, 'Ax', []);
			parse(p, channel, varargin{:});
			channel 			= p.Results.Channel;
			numWaveforms 		= p.Results.NumWaveforms;
			clusters 			= p.Results.Clusters;
			selectedCluster 	= p.Results.SelectedCluster;
			referenceCluster 	= p.Results.ReferenceCluster;
			yRange 				= p.Results.YLim;
			frameRate 			= p.Results.FrameRate;
			maxShown 			= p.Results.MaxShown;
			waveformWindow 		= p.Results.WaveformWindow;
			selectedSampleIndex	= p.Results.SelectedSampleIndex;
			featureAxisLim		= p.Results.FeatureAxisLim;
			polygon				= p.Results.Polygon;
			plotMean 			= p.Results.PlotMean;
			ax 					= p.Results.Ax;

			if isempty(waveformWindow)
				waveformWindow = obj.Spikes(channel).WaveformWindow;
			end
			t 			= obj.Spikes(channel).WaveformTimestamps;
			sampleIndex	= obj.Spikes(channel).SampleIndex;
			waveforms 	= obj.Spikes(channel).Waveforms;
			classes 	= obj.Spikes(channel).Cluster.Classes;
			feature 	= obj.Spikes(channel).Feature.Coeff;
			threshold 	= obj.Spikes(channel).Threshold.Threshold;

			% If blackrock, convert data to 'uV'
			if strcmpi(obj.System, 'Blackrock')
				waveforms = waveforms/4;
				threshold = double(threshold)/4;
			end

			if ~isempty(clusters)
				selected 	= ismember(classes, clusters);
				sampleIndex = sampleIndex(selected);
				waveforms 	= waveforms(selected, :);
				classes 	= classes(selected);
				feature 	= feature(selected, :);
			end

			if ~isempty(selectedSampleIndex)
				selected 	= ismember(sampleIndex, selectedSampleIndex);
				sampleIndex = sampleIndex(selected);
				waveforms 	= waveforms(selected, :);
				classes 	= classes(selected);
				feature 	= feature(selected, :);
			end

			numWaveformsTotal = size(waveforms, 1);

			if isempty(yRange)
				yRange = [min(waveforms(:)), max(waveforms(:))];
			end

			if isempty(ax) || nnz(ishandle(ax)) == 0
				hFigure = figure('Units', 'Normalized', 'OuterPosition', [0.7, 0, 0.3, 1]);
				hAxes1 = subplot(2, 1, 1);
				hAxes2 = subplot(2, 1, 2);
			else
				hAxes1 = ax(1);
				hAxes2 = ax(2);
				if ishandle(hAxes1)
					hFigure = hAxes1.Parent;
				else
					hFigure = hAxes2.Parent;
				end
			end

			if ishandle(hAxes1)
				axes(hAxes1)
				hold(hAxes1, 'on')
				hLegends = [];
				for iCluster = unique(nonzeros(classes))'
					inCluster = classes == iCluster;
					if sum(inCluster) == 0
						continue
					end
					percentage = 100*sum(inCluster)/size(obj.Spikes(channel).Waveforms, 1);
					percentage = [num2str(percentage, '%.1f'), '%'];
					count = sum(inCluster);
					if count < 1000
						count = num2str(count);
					else
						count = [num2str(count/1000, '%.1f'), 'k'];
					end

					if isempty(selectedCluster)
						[thisColor, ~] = TetrodeRecording.GetColorAndStyle(iCluster);
					else
						if iCluster == selectedCluster
							[thisColor, ~] = TetrodeRecording.GetColorAndStyle(iCluster);
							if thisColor == 'k'
								thisColor = 'r';
							end
						else
							thisColor = 'k';
						end
					end
					dispName = ['Cluster ', num2str(iCluster), ' (', percentage, ' | ', count, ')'];
					% h = scatter3(hAxes1, feature(inCluster, 1), feature(inCluster, 2), feature(inCluster, 3), 1, thisColor, 'DisplayName', dispName);
					h = plot3(hAxes1, feature(inCluster, 1), feature(inCluster, 2), feature(inCluster, 3), thisColor, LineStyle='none', Marker='.', MarkerSize=1, DisplayName=dispName);
					if isempty(selectedCluster) || (~isempty(selectedCluster) && iCluster == selectedCluster)
						hLegends = [hLegends, h];
						if iCluster == selectedCluster
							title(hAxes2, dispName)
						end
					end
				end
				hold(hAxes1, 'off')

				if isempty(featureAxisLim)
					axis(hAxes1, 'auto')
				else
					xlim(hAxes1, featureAxisLim(1, :));
					ylim(hAxes1, featureAxisLim(2, :));
					zlim(hAxes1, featureAxisLim(3, :));
				end
				xlabel(hAxes1, '1st Coefficient')
				ylabel(hAxes1, '2nd Coefficient')
				zlabel(hAxes1, '3rd Coefficient')
				if isempty(selectedCluster)
					title(hAxes1, 'Feature space')
				end
				legend(hLegends, 'Location', 'Best')
			end

			if ishandle(hAxes2)
				axes(hAxes2)
				hold(hAxes2, 'on')
				hLegends = [];
				hAxes2.UserData.hWaveforms = [];
				hAxes2.UserData.iWaveform = 0;
				hLegends = [hLegends, line(hAxes2, 'XData', [obj.Spikes(channel).WaveformWindow(1), 0], 'YData', repmat(mean(threshold), [1, 2]), 'Color', 'k', 'LineWidth', 3, 'DisplayName', ['Threshold (', num2str(mean(threshold)), ' \muV)'])];
				legend(hLegends, 'AutoUpdate', 'off', 'Location', 'Best')
				xlim(hAxes2, waveformWindow)
				ylim(hAxes2, yRange)

				if frameRate > 0
					hTimer = timer(...
						'ExecutionMode', 'FixedSpacing',...
					 	'Period', round((1/frameRate)*1000)/1000,...
					 	'TimerFcn', {@TetrodeRecording.OnPlotChannelRefresh, hAxes2, t, waveforms, numWaveforms, numWaveformsTotal, classes}...
					 	);
					hAxes2.UserData.hTimer = hTimer;
					hFigure.KeyPressFcn = {@TetrodeRecording.OnKeyPress, hTimer};
					hFigure.CloseRequestFcn = {@TetrodeRecording.OnFigureClosed, hTimer};
					start(hTimer);
				else
					xlabel(hAxes2, 'Time (ms)');
					ylabel(hAxes2, 'Voltage (\muV)');
					if isempty(selectedCluster)
						title(hAxes2, 'Waveforms');
					end
					for iCluster = unique(nonzeros(classes))'
						% Skip this cluster in some modes
						if (~isempty(selectedCluster) && ~ismember(iCluster, [selectedCluster, referenceCluster]))
							continue
						end

						thisWaveforms = waveforms(classes==iCluster, :);
						
						if iCluster == referenceCluster
							thisColor = 'k';
							thisStyle = '--';
						else
							[thisColor, thisStyle] = TetrodeRecording.GetColorAndStyle(iCluster);
						end
						if plotMean
							thisMean = mean(thisWaveforms, 1);
							thisStd = std(thisWaveforms, 0, 1);
							thisUp = prctile(thisWaveforms, 95, 1);
							thisDown = prctile(thisWaveforms, 5, 1);
							line(hAxes2, t, thisMean, 'LineStyle', thisStyle, 'Color', thisColor);
							patch(hAxes2, [t, t(end:-1:1)], [thisDown, thisUp(end:-1:1)], thisColor,...
								'FaceAlpha', 0.15, 'EdgeColor', 'none');
							patch(hAxes2, [t, t(end:-1:1)], [thisMean - thisStd, thisMean(end:-1:1) + thisStd(end:-1:1)], thisColor,...
								'FaceAlpha', 0.4, 'EdgeColor', 'none');
							line(hAxes2, t, [thisMean - thisStd; thisMean + thisStd], 'LineStyle', '--', 'Color', thisColor);
							line(hAxes2, t, [thisDown; thisUp], 'LineStyle', ':', 'Color', thisColor);
						else
							if isempty(maxShown) || maxShown == 0 || size(thisWaveforms, 1) <= maxShown
								percentShown = 100;
							else
								[~, I] = sort(sum(thisWaveforms, 2));
								thisWaveforms = thisWaveforms(I(1:ceil(size(thisWaveforms, 1)/maxShown):end), :);
							end
							line(hAxes2, t, thisWaveforms, 'LineStyle', thisStyle, 'Color', thisColor);
						end
					end
				end
			end
		end

		function Raster(obj, channels, varargin)
			p = inputParser;
			addRequired(p, 'Channels', @isnumeric);
			addOptional(p, 'Reference', 'CueOn', @ischar);
			addOptional(p, 'Event', 'PressOn', @ischar);
			addOptional(p, 'Exclude', 'LickOn', @ischar);
			addParameter(p, 'AlignTo', 'Event', @ischar);
			addParameter(p, 'Sort', true, @islogical);
			addParameter(p, 'ExtendedWindow', [-2, 2], @isnumeric);
			addParameter(p, 'Clusters', [], @isnumeric);
			addParameter(p, 'XLim', [], @isnumeric);
			addParameter(p, 'SelectedSampleIndex', [], @isnumeric);
			addParameter(p, 'Ax', []);
			parse(p, channels, varargin{:});
			channels 			= p.Results.Channels;
			reference 			= p.Results.Reference;
			event 				= p.Results.Event;
			exclude 			= p.Results.Exclude;
			alignTo 			= p.Results.AlignTo;
			doSort 				= p.Results.Sort;
			extendedWindow 		= p.Results.ExtendedWindow;
			clusters 			= p.Results.Clusters;
			xRange 				= p.Results.XLim;
			selectedSampleIndex	= p.Results.SelectedSampleIndex;
			ax 					= p.Results.Ax;

			if ~isempty(reference)
				referenceDisplayName = reference;
				reference = obj.DigitalEvents.(reference);
			else
				reference = [];
			end
			if ~isempty(event)
				eventDisplayName = event;
				event = obj.DigitalEvents.(event);
			else
				event = [];
			end
			if ~isempty(exclude)
				exclude = obj.DigitalEvents.(exclude);
			else
				exclude = [];
			end

			% Recalculate timestamps relative to cue on
			% Find the first lever press (true first movement: before any lick/press has occured since cue on)

			% Get spikes between two reference and first event
			reference = sort(reference);
			event = sort(event);
			[reference, event] = TetrodeRecording.FindFirstInTrial(reference, event, exclude);

			% Bin spikes into trials
			for iChannel = channels
				[sampleIndex, spikes, trials] = obj.GetSpikesByTrial(iChannel, 'Reference', reference, 'Event', event, 'Clusters', clusters,...
					'Window', extendedWindow, 'WindowReference', 'StartAndEnd');

				if ~isempty(selectedSampleIndex)
					selected 	= ismember(sampleIndex, selectedSampleIndex);
					sampleIndex = sampleIndex(selected);
					spikes 		= spikes(selected);
					trials 		= trials(selected);
				end

				% Sort trials by time to movement
				if doSort
					[~, I] = sort(reference - event);
					trialsSorted = changem(trials, 1:length(unique(I)), I);	% !!! changem requires mapping toolbox.
				else
					trialsSorted = trials;
				end

				if isempty(ax)
					hFigure = figure('Units', 'Normalized', 'OuterPosition', [0, 0, 0.75, 1]);
					hAxes = axes(hFigure);
				else
					hAxes = ax;
					axes(hAxes);
				end

				if strcmpi(alignTo, 'Event') || strcmpi(alignTo, 'Movement')
					spikesRelative = spikes - event(trials);
					eventRelative = reference(trials) - event(trials);
					eventDisplayNameRelative = referenceDisplayName; 
					referenceDisplayNameRelative = eventDisplayName; 
				elseif strcmpi(alignTo, 'Reference') || strcmpi(alignTo, 'Cue')
					spikesRelative = spikes - reference(trials);
					eventRelative = event(trials) - reference(trials);
					eventDisplayNameRelative = eventDisplayName; 
					referenceDisplayNameRelative = referenceDisplayName; 
				end
				hold on
				plot(hAxes, spikesRelative, trialsSorted, '.',...
					'MarkerSize', 5,...
					'MarkerEdgeColor', 'k',...
					'MarkerFaceColor', 'k',...
					'LineWidth', 1.5,...
					'DisplayName', 'Spike'...
				)
				plot(hAxes, eventRelative, trialsSorted, '.',...
					'MarkerSize', 10,...
					'MarkerEdgeColor', 'r',...
					'MarkerFaceColor', 'r',...
					'LineWidth', 1.5,...
					'DisplayName', eventDisplayNameRelative...
				)
				title(hAxes, 'Spike raster')
				xlabel(hAxes, ['Time relative to ', referenceDisplayNameRelative, ' (s)'])
				ylabel(hAxes, 'Trial')
				legend(hAxes, 'Location', 'NorthWest');%, 'FontSize', 12);
				if ~isempty(xRange)
					xlim(hAxes, xRange);
				end
				hold off

				hAxes.UserData.PlotParams = p.Results;
			end
		end

		function [trainOn, trainOff] = GetStimTrainTimestamps(obj)

			cueOn = sort(obj.DigitalEvents.CueOn);
			pulseOn = sort(obj.DigitalEvents.StimOn);
			pulseOff = sort(obj.DigitalEvents.StimOff);

			% Get the start and end timestamps of a stim train.
			[cueOnStimTrials, trainOn] = TetrodeRecording.FindFirstInTrial(cueOn, pulseOn);
			[~, trainOff] = TetrodeRecording.FindLastInTrial(cueOn, pulseOff);
		end

		% TODO: Clean up this messy poop code
		function StimData = ReadStimData(obj, ptr, channels, varargin)
			p = inputParser;
			addParameter(p, 'Window', [-20, 20], @isnumeric); % how many milliseconds before and after stim on to read.
			addParameter(p, 'MaxTrains', [], @isnumeric);
			parse(p, varargin{:});
			readWindow = p.Results.Window * 0.001;
			maxTrains = p.Results.MaxTrains;

			[trainOn, trainOff] = obj.GetStimTrainTimestamps();
			stimOn = obj.DigitalEvents.StimOn;
			stimOff = obj.DigitalEvents.StimOff;
			if (~isempty(maxTrains))
				trainOn = trainOn(1:maxTrains);
				trainOff = trainOff(1:maxTrains);
				stimOn = stimOn(stimOn <= trainOff(end));
				stimOff = stimOff(stimOff <= trainOff(end));
			end
				
			rig = TetrodeRecording.GetRig(obj.Path);
			if (rig == 1)
				channelMap = ptr.ChannelMap.Rig1;
			else
				channelMap = ptr.ChannelMap.Rig2;
			end

			% Convert to file channel
			% Terminology:
			%   - openNSx: channels, 1 : n, however many channels were recorded, empty channels are removed with no empty spacing. 2 rigs and 10 disabled channels: read channel 1:(64-10);
			%   - channelMap = ptr.ChannelMap(ptr.SelectedChannels): index: channel index in SpikeSort result. value: channel index for openNSx
			channelMap = channelMap(ptr.SelectedChannels);
			channels = channelMap(channels);

			sampleRate = obj.FrequencyParameters.AmplifierSampleRate;

			% First do a trial read to get channel mapping info
			filename = [obj.Path, obj.Files{end}];
			% NSx = openNSx(filename, 'read', 'duration', '1', 'sec');
			% ismember([NSx.ElectrodesInfo.ElectrodeID], rawChannels)

			% Max num of samples in a train for preallocating
			maxTrainLength = max(trainOff - trainOn) + diff(readWindow);
			maxTrainLength = ceil(sampleRate * maxTrainLength);

			StimData.Data = zeros(length(trainOn), length(channels), maxTrainLength);
			StimData.Timestamps = zeros(length(trainOn), maxTrainLength);

			% First read the first ten seconds to get sysInitDelay
			NSx = openNSx(filename, 'read', 'channels', channels, 'duration', [0, 10], 'sec');
			if iscell(NSx.Data)
				sysInitDelay = length(NSx.Data{1})/sampleRate;
				disp(['Truncated data. Substracting sysInitDelay ', num2str(sysInitDelay)]);
			else
				sysInitDelay = 0;
				disp(['ALL OKAY ', num2str(sysInitDelay)]);
			end

			for iTrain = 1:length(trainOn)
				startTime = tic();
				
				TetrodeRecording.TTS(['Reading train ', num2str(iTrain), '/', num2str(length(trainOn)), '...']);
				realReadWindow = sysInitDelay + readWindow + [trainOn(iTrain), trainOff(iTrain)];
				NSx = openNSx(filename, 'read', 'channels', channels, 'duration', realReadWindow, 'sec');
				numSamples = floor(NSx.MetaTags.DataPoints);
				firstSampleIndex = floor(NSx.MetaTags.Timestamp);

				if (iTrain == 1)
					electrodesInfo = NSx.ElectrodesInfo;
				end

				StimData.Data(iTrain, :, 1:numSamples) = NSx.Data;
                
				StimData.Timestamps(iTrain, 1:numSamples) = (firstSampleIndex : firstSampleIndex + numSamples - 1) / sampleRate;

				dur = toc(startTime);
				TetrodeRecording.TTS([num2str(dur*1000), ' ms.\n']);
			end

			StimData.StimOn = stimOn;
			StimData.StimOff = stimOff;
			StimData.TrainOn = trainOn;
			StimData.TrainOff = trainOff;
			StimData.Window = readWindow;
			StimData.ElectrodesInfo = electrodesInfo;
			StimData.Filename = filename;
			StimData.StartTime = obj.StartTime;
			StimData.SampleRate = sampleRate;
		end

		function RasterStim(obj, channels, varargin)
			p = inputParser;
			addRequired(p, 'Channels', @isnumeric);
			addParameter(p, 'ExtendedWindow', [-1, 1], @isnumeric);
			addParameter(p, 'Clusters', [], @isnumeric);
			addParameter(p, 'XLim', [], @isnumeric);
			addParameter(p, 'SelectedSampleIndex', [], @isnumeric);
			addParameter(p, 'Ax', []);
            addParameter(p, 'TrialEvent', 'Mot2BusyOn', @ischar);
            addParameter(p, 'StimOnEvent', 'StimOn', @ischar);
            addParameter(p, 'StimOffEvent', 'StimOff', @ischar);
            addParameter(p, 'TwoColorExperiment', false, @islogical)
			parse(p, channels, varargin{:});
			channels 			= p.Results.Channels;
			extendedWindow 		= p.Results.ExtendedWindow;
			clusters 			= p.Results.Clusters;
			xRange 				= p.Results.XLim;
			selectedSampleIndex	= p.Results.SelectedSampleIndex;
			ax 					= p.Results.Ax;
            isTCE               = p.Results.TwoColorExperiment;

            if ~isTCE
			    cueOn = sort(obj.DigitalEvents.(p.Results.TrialEvent));
			    pulseOn = sort(obj.DigitalEvents.(p.Results.StimOnEvent));
			    pulseOff = sort(obj.DigitalEvents.(p.Results.StimOffEvent));
    
			    % Get spikes between first pulse start and last pulse end
			    [cueOnStimTrials, trainOn] = TetrodeRecording.FindFirstInTrial(cueOn, pulseOn);
			    [~, trainOff] = TetrodeRecording.FindLastInTrial(cueOn, pulseOff);
            else
                [tce, stimOn, stimOff, trainIndices] = obj.LoadTwoColorExperiment();
                nPulses = length(stimOn);
            end

			% Bin spikes into trials
			for iChannel = channels
                if ~isTCE
				    [sampleIndex, spikes, trials] = obj.GetSpikesByTrial(iChannel, 'Reference', trainOn, 'Event', trainOff, 'Clusters', clusters,...
					    'Window', extendedWindow, 'WindowReference', 'StartAndEnd');
                else
                    sel = ismember(obj.Spikes(iChannel).Cluster.Classes, clusters);
                    sampleIndex = obj.Spikes(iChannel).SampleIndex(sel);
                    spikes = obj.Spikes(iChannel).Timestamps(sel);

                    % Assign to trials
                    trials = NaN(size(spikes));
                    spikesRelative = NaN(size(spikes));
                    for iPulse = 1:nPulses
                        sel = spikes >= stimOn(iPulse) + extendedWindow(1) & spikes <= stimOn(iPulse) + extendedWindow(2);
                        trials(sel) = iPulse;
                        spikesRelative(sel) = spikes(sel) - stimOn(iPulse);
                    end
                end

				if ~isempty(selectedSampleIndex)
					sel = ismember(sampleIndex, selectedSampleIndex);
					sampleIndex = sampleIndex(sel);
					spikes = spikes(sel);
					trials = trials(sel);
                    if isTCE
                        spikesRelative = spikesRelative(sel);
                    end
				end

				if isempty(ax)
					hFigure = figure('Units', 'Normalized', 'OuterPosition', [0, 0, 0.75, 1]);
					hAxes = axes(hFigure);
				else
					hAxes = ax;
					axes(hAxes);
				end

                if isTCE
                    trainHash = tce.getStimHash();
                    pulseHash = trainHash(trainIndices);

                    [~, trainOrder] = sort(trainHash, 'ascend');
                    [~, pulseOrder] = sort(pulseHash, 'ascend');
                    assert(length(pulseOrder) == max(pulseOrder) && min(pulseOrder) == 1)
                    trialsSorted = changem(trials, 1:length(pulseOrder), pulseOrder);

                    hold(hAxes, 'on')
                    plot(hAxes, 1e3*spikesRelative, trialsSorted, 'k.', MarkerSize=5)
                    ylim(hAxes, [0, nPulses + 1])
                    hAxes.YAxis.Direction = 'reverse';

                    % Mark a box around the stim window
                    for iTrain = 1:length(tce.Log)
                        selPulse = trainIndices == iTrain;
                        iPulseStart = strfind(selPulse, [0, 1]) + 1;
                        iPulseEnd = strfind(selPulse, [1, 0]);
                        if isempty(iPulseStart)
                            iPulseStart = 1;
                        end
                        if isempty(iPulseEnd)
                            iPulseEnd = nPulses;
                        end
                        iPulseStart = find(pulseOrder == iPulseStart);
                        iPulseEnd = find(pulseOrder == iPulseEnd);
                        pulseWidth = tce.Log(iTrain).params.pulseWidth;
                        switch tce.Log(iTrain).wavelength
                            case {473, 470, 465}
                                color = [0.2, 0.2, 0.8];
                            case {593, 635}
                                color = [0.8, 0.2, 0.2];
                            otherwise
                                color = [0.2, 0.2, 0.2];
                                warning('Cannot assign color to unknown wavelength %g, using gray instead', tce.Log(iTrain).wavelength)
                        end
                        alpha = 0.05 + 0.25*((tce.Log(iTrain).params.iPower - 1)./(length(tce.Params.targetPowers) - 1));
                        % alpha = 0.2 + 0.6*((tce.Log(iTrain).params.iPower - 1)./(length(tce.Params.targetPowers) - 1));
                        patch(hAxes, 1e3*[0, pulseWidth, pulseWidth, 0], [iPulseStart, iPulseStart, iPulseEnd, iPulseEnd], color, ...
                            FaceAlpha=alpha, EdgeColor='none')                        
                    end
                    xlabel(hAxes, 'Time (ms)')
                    ylabel(hAxes, 'Trial')

                    hold(hAxes, 'off')
                else
				    spikesRelative = spikes - trainOn(trials);
    
				    edges = [trainOn, trainOff(end)];
				    [~, ~, trialsPulseOn] = histcounts(pulseOn, edges);
				    [~, ~, trialsPulseOff] = histcounts(pulseOff, edges);

                    trainOn1 = zeros(size(pulseOn));
                    trainOn2 = zeros(size(pulseOff));
                    trainOn1(trialsPulseOn > 0) = trainOn(trialsPulseOn(trialsPulseOn > 0));
                    trainOn2(trialsPulseOff > 0) = trainOn(trialsPulseOff(trialsPulseOff > 0));
                    
				    pulseOnRelative = pulseOn - trainOn1;
				    pulseOffRelative = pulseOff - trainOn2;
    
				    hold(hAxes, 'on')
				    plot(hAxes, spikesRelative, trials, '.',...
					    'MarkerSize', 5,...
					    'MarkerEdgeColor', 'k',...
					    'MarkerFaceColor', 'k',...
					    'LineWidth', 1.5,...
					    'DisplayName', 'Spike'...
				    )
				    plot(hAxes, pulseOnRelative, trialsPulseOn, '.',...
					    'MarkerSize', 5,...
					    'MarkerEdgeColor', 'b',...
					    'MarkerFaceColor', 'b',...
					    'LineWidth', 1.5,...
					    'DisplayName', 'Pulse On'...
				    )
				    plot(hAxes, pulseOffRelative, trialsPulseOff, '.',...
					    'MarkerSize', 5,...
					    'MarkerEdgeColor', 'r',...
					    'MarkerFaceColor', 'r',...
					    'LineWidth', 1.5,...
					    'DisplayName', 'Pulse Off'...
				    )
				    title(hAxes, 'Spike raster')
				    xlabel(hAxes, 'Time relative to Stim On (s)')
				    ylabel(hAxes, 'Trial')
				    legend(hAxes, 'Location', 'NorthWest');
				    if ~isempty(xRange)
					    xlim(hAxes, xRange);
                    end
				    hold(hAxes, 'off')
    
                    hAxes.UserData.PlotParams = struct('Reference', p.Results.StimOnEvent, 'Event', p.Results.StimOffEvent, 'Exclude', '', 'AlignTo', 'reference');
                end
			end
        end

        function [tce, tOn, tOff, trainIndices] = LoadTwoColorExperiment(obj, varargin)
            p = inputParser();
            % p.addParameter('pulseWidthErrorMargin', 1e-3, @isnumeric)
            p.addParameter('pulseWidthErrorMargin', Inf, @isnumeric)
            % p.addParameter('minPulseWidth', 1e-4, @isnumeric)
            p.addParameter('minPulseWidth', 0, @isnumeric)
            p.parse(varargin{:})

            if strcmpi(obj.System, 'intan')
                if strcmpi(obj.Path(1:3), 'Z:\')
                    obj.Path = strrep(obj.Path, 'Z:\', 'C:\SERVER\');
                end
                file = dir(sprintf('%s\\..\\%s.mat', obj.Path, obj.GetExpName(includeSuffix=false)));
                assert(~isempty(file), 'Cannot find file %s', sprintf('%s\\..\\%s.mat', obj.Path, obj.GetExpName(includeSuffix=false)))
            elseif strcmpi(obj.System, 'neuropixel')
                file = dir(fullfile(obj.Path.nidq, sprintf('..\\..\\%s.mat', obj.GetExpName(includeSuffix=false))));
                if isempty(file)
                    file = dir(fullfile(obj.Path.nidq, sprintf('..\\%s.mat', obj.GetExpName(includeSuffix=false))));                
                    assert(~isempty(file), 'Cannot find file %s', fullfile(obj.Path.nidq, sprintf('..\\..\\%s.mat', obj.GetExpName(includeSuffix=false))))
                end
            else
                error();
            end

            tce = load(sprintf('%s\\%s', file.folder, file.name));
            tce = tce.obj;
            assert(isa(tce, 'TwoColorExperiment'))
            clear file
            
            tOn = obj.DigitalEvents.StimOn;
            tOff = obj.DigitalEvents.StimOff;
            % sel = (tOff - tOn) >= p.Results.minPulseWidth;
            % tOn = tOn(sel);
            % tOff = tOff(sel);
            obj.DigitalEvents.StimOn = tOn;
            obj.DigitalEvents.StimOff = tOff;
            
            nPulsesPerTrain = arrayfun(@(log) log.params.nPulses, tce.Log);
            pulseWidth = arrayfun(@(log) repmat(log.params.pulseWidth, [1, log.params.nPulses]), tce.Log, UniformOutput=false);
            pulseWidth = cat(2, pulseWidth{:});
            
            % Verify congruence between Intan shutter events and TwoColorExperiment.Log
            nPulsesTCE = sum(nPulsesPerTrain);
            nPulsesEphys = nnz(tOn);
            assert(nnz(tOn) == nnz(tOff));
            if nPulsesTCE < nPulsesEphys
                warning('Hey I am taking the liberty of removing the last %i stimOn/stimOff events from Ephys (total %i) for ya because they were not in TwoColorExperiment.Log (total %i). You prolly forgot to save at the end after doing some manual stim ya blockhead.', nPulsesEphys-nPulsesTCE, nPulsesEphys, nPulsesTCE);
                tOn = tOn(1:sum(nPulsesPerTrain));
                tOff = tOff(1:sum(nPulsesPerTrain));
                obj.DigitalEvents.StimOn = tOn;
                obj.DigitalEvents.StimOff = tOff;
            elseif nPulsesTCE > nPulsesEphys
                dt.tce = seconds(diff(arrayfun(@(log) log.mirrorStartTime, [tce.Log]), 1));
                assert(all(nPulsesPerTrain==mean(nPulsesPerTrain)), 'HUH? Always %g pulses per train? What a wild assertion no wonder why it was not met.', mean(nPulsesPerTrain))
                dt.ephys = diff(tOn(1:mean(nPulsesPerTrain):end), 1);

                % Remove tail of tce
                if sum(dt.tce(1:nPulsesEphys/mean(nPulsesPerTrain)-1) - dt.ephys) < sum(dt.tce(end-nPulsesEphys/mean(nPulsesPerTrain)+2:end) - dt.ephys)
                    warning('Hey I am taking the liberty of removing the last %i pulses from TCE (total %i) for ya because they were not in Ephys (total %i). You prolly forgot to save at the end after doing some manual stim ya blockhead.', nPulsesTCE - nPulsesEphys, nPulsesTCE, nPulsesEphys);
                    tce.Log(end - nPulsesEphys/mean(nPulsesPerTrain) + 1 : end) = [];

                    nPulsesPerTrain = arrayfun(@(log) log.params.nPulses, tce.Log);
                    pulseWidth = arrayfun(@(log) repmat(log.params.pulseWidth, [1, log.params.nPulses]), tce.Log, UniformOutput=false);
                    pulseWidth = cat(2, pulseWidth{:});
                                        
                % Remove head of tce
                else
                    warning('Hey I am taking the liberty of removing the first %i pulses from TCE (total %i) for ya because they were not in Ephys (total %i). You prolly forgot to save at the end after doing some manual stim ya blockhead.', nPulsesTCE - nPulsesEphys, nPulsesTCE, nPulsesEphys);
                    tce.Log(1 : end - nPulsesEphys/mean(nPulsesPerTrain)) = [];


                    nPulsesPerTrain = arrayfun(@(log) log.params.nPulses, tce.Log);
                    pulseWidth = arrayfun(@(log) repmat(log.params.pulseWidth, [1, log.params.nPulses]), tce.Log, UniformOutput=false);
                    pulseWidth = cat(2, pulseWidth{:});
                end
            end
            assert(sum(nPulsesPerTrain) == nnz(tOn), 'Intan recorded %i shutterOn events while TwoColorExperiment.Log has %i.', nnz(tOn), sum(nPulsesPerTrain));
            assert(sum(nPulsesPerTrain) == nnz(tOff), 'Intan recorded %i shutterOn events while TwoColorExperiment.Log has %i.', nnz(tOn), sum(nPulsesPerTrain));
            nPulses = nnz(tOn);
            % fprintf('Intan & TwoColorExperiment.Log both recorded %i shutter pulses.\n', nnz(tOn))
            
            % Pulse durations should match between Intan and TCE as well.
            assert(all(abs(tOff - tOn - pulseWidth) < p.Results.pulseWidthErrorMargin), 'Only %i/%i pulseWidths agree (df<%gs).', ...
                nnz(abs(tOff - tOn - pulseWidth) < p.Results.pulseWidthErrorMargin), nPulses, p.Results.pulseWidthErrorMargin)
            % fprintf('All %i pulseWidths agree (df<%gs).\n', nPulses, p.Results.pulseWidthErrorMargin)
            
            % Generate pulse->train map
            iPulse = 0;
            trainIndices = NaN(1, nPulses);
            for iTrain = 1:length(tce.Log)
                trainIndices(iPulse + 1:iPulse + nPulsesPerTrain(iTrain)) = iTrain;
                iPulse = iPulse + nPulsesPerTrain(iTrain);
            end
        end

		function PETH(obj, channels, varargin)
			p = inputParser;
			addRequired(p, 'Channels', @isnumeric);
			addOptional(p, 'Reference', 'CueOn', @ischar);
			addOptional(p, 'Event', 'PressOn', @ischar);
			addOptional(p, 'Exclude', 'LickOn', @ischar);
			addParameter(p, 'Clusters', [], @isnumeric);
			addParameter(p, 'MinTrialLength', 0, @isnumeric);
			addParameter(p, 'Bins', 5, @isnumeric);
			addParameter(p, 'BinMethod', 'percentile', @ischar);
			addParameter(p, 'SpikeRateWindow', 100, @isnumeric);
			addParameter(p, 'ExtendedWindow', [0, 0], @isnumeric);
			addParameter(p, 'SelectedSampleIndex', [], @isnumeric);
			addParameter(p, 'XLim', [], @isnumeric);
			addParameter(p, 'LineStyle', '-', @ischar);
			addParameter(p, 'Ax', []);
			parse(p, channels, varargin{:});
			channels 			= p.Results.Channels;
			reference 			= p.Results.Reference;
			event 				= p.Results.Event;
			exclude 			= p.Results.Exclude;
			clusters 			= p.Results.Clusters;
			minTrialLength 		= p.Results.MinTrialLength;
			nBins 				= p.Results.Bins;
			binMethod 			= p.Results.BinMethod;
			spikeRateWindow 	= p.Results.SpikeRateWindow;
			extendedWindow 		= p.Results.ExtendedWindow;
			selectedSampleIndex	= p.Results.SelectedSampleIndex;
			xRange 				= p.Results.XLim;			
			lineStyle			= p.Results.LineStyle;			
			ax 					= p.Results.Ax;

			if ~isempty(reference)
				referenceDisplayName = reference;
				reference = obj.DigitalEvents.(reference);
			else
				reference = [];
			end
			if ~isempty(event)
				eventDisplayName = event;
				event = obj.DigitalEvents.(event);
			else
				event = [];
			end
			if ~isempty(exclude)
				exclude = obj.DigitalEvents.(exclude);
			else
				exclude = [];
			end

			reference = sort(reference);
			event = sort(event);
			[reference, event] = TetrodeRecording.FindFirstInTrial(reference, event, exclude);

			% Bin trials according to trial length (t(event) - t(reference))
			trialLength = event - reference;
			switch binMethod
				case 'percentile'
					edges = prctile(trialLength(trialLength > minTrialLength), 0:(100/nBins):100);
				case 'equal'
					edges = linspace(max(minTrialLength, min(trialLength)), max(trialLength), nBins + 1);
				otherwise
					error('Unrecognized bin method.')
			end
			[NTrials, ~, bins] = histcounts(trialLength, edges);

			for iChannel = channels
				[sampleIndex, spikes, trials] = obj.GetSpikesByTrial(iChannel, 'Reference', reference, 'Event', event, 'Clusters', clusters,...
					'Window', extendedWindow, 'WindowReference', 'StartAndEnd');

				if ~isempty(selectedSampleIndex)
					selected = ismember(sampleIndex, selectedSampleIndex);
					sampleIndex = sampleIndex(selected);
					spikes 		= spikes(selected);
					trials 		= trials(selected);
				end

				if isempty(ax)
					hAxes = axes(figure());
				else
					hAxes = ax;
					axes(hAxes);
				end
				hold on
				for iBin = 1:nBins
					inBin = ismember(trials, find(bins == iBin));
					cutOff = -edges(iBin);
					spikesRelative = spikes(inBin) - event(trials(inBin)); % Spike times relative to event
					spikesRelative = spikesRelative(spikesRelative > (cutOff + extendedWindow(1)) & spikesRelative < extendedWindow(2));
					% Windows for estimating spike rate
					thisEdges = (cutOff + extendedWindow(1)):(spikeRateWindow/1000):extendedWindow(2);
					if length(thisEdges) < 3
						continue
					end
					% if thisEdges(end) < 0
					% 	thisEdges(end + 1) = 0;
					% end
					thisSpikeRate = histcounts(spikesRelative, thisEdges);
					thisSpikeRate = (1000*thisSpikeRate/spikeRateWindow)/NTrials(iBin);
					thisCenters = (thisEdges(1:end - 1) + thisEdges(2:end))/2;

					[thisColor, thisStyle] = TetrodeRecording.GetColorAndStyle(iBin, 'Styles', {lineStyle});
					plot(hAxes, thisCenters, thisSpikeRate, [thisColor, thisStyle],...
						'DisplayName', ['[', num2str(-cutOff, 2), ' s, ', num2str(edges(iBin + 1), 2), ' s] (', num2str(NTrials(iBin)), ' trials)'],...
						'LineWidth', 1);
				end
				xlabel(hAxes, ['Time relative to ', eventDisplayName, ' (s)']);
				ylabel(hAxes, 'Mean firing rate (Spikes/s)')
				legend(hAxes, 'Location', 'Best');
				title(hAxes, 'Peri-event time histogram');
				if ~isempty(xRange)
                    if numel(xRange) == 2
					    xlim(hAxes, xRange);
                    else
                        xlim(hAxes, xRange(1, :));
                    end
				end				
				hold off
			end
		end

		function varargout = PETHistCounts(obj, channel, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addParameter(p, 'Reference', 'CueOn', @ischar);
			addParameter(p, 'Event', 'PressOn', @ischar);
			addParameter(p, 'Exclude', 'LickOn', @ischar);
			addParameter(p, 'Clusters', [], @isnumeric);
			addParameter(p, 'TrialLength', 6, @isnumeric);
			addParameter(p, 'AllowedTrialLength', [0, Inf], @isnumeric);
			addParameter(p, 'SpikeRateWindow', 100, @isnumeric); % in ms
			addParameter(p, 'ExtendedWindow', 1, @isnumeric); % Extend window after event
			addParameter(p, 'MoveOnsetCorrection', [], @isnumeric); % Modify movement onset time for each trial, list should be as long as number of trials
			parse(p, channel, varargin{:});
			channel 			= p.Results.Channel;
			reference 			= p.Results.Reference;
			event 				= p.Results.Event;
			exclude 			= p.Results.Exclude;
			clusters 			= p.Results.Clusters;
			trialLength 		= p.Results.TrialLength;
			allowedTrialLength	= p.Results.AllowedTrialLength;
			spikeRateWindow 	= p.Results.SpikeRateWindow;
			extendedWindow 		= p.Results.ExtendedWindow;
			moveOnsetCorrection	= p.Results.MoveOnsetCorrection;

			if ~isempty(reference)
				referenceDisplayName = reference;
				reference = obj.DigitalEvents.(reference);
			else
				reference = [];
			end
			if ~isempty(event)
				eventDisplayName = event;
				event = obj.DigitalEvents.(event);
			else
				event = [];
			end
			if ~isempty(exclude)
				exclude = obj.DigitalEvents.(exclude);
			else
				exclude = [];
			end

			reference = sort(reference);
			event = sort(event);
			[reference, event, ~, ~, toRemove] = TetrodeRecording.FindFirstInTrial(reference, event, exclude);

			if ~isempty(moveOnsetCorrection)
				moveOnsetCorrection(toRemove) = [];
				moveOnsetCorrection(moveOnsetCorrection>0 | moveOnsetCorrection<-4) = 0;
				event = event + moveOnsetCorrection;
			end

			sel = (event > trialLength) & ((event - reference) >= allowedTrialLength(1)) & ((event - reference) <= allowedTrialLength(2));
			reference = reference(sel);
			event = event(sel);

			if isempty(event)
				varargout = {[], [], 0};
				return
			end

			% Get spike timestamps
			spikes 	= obj.Spikes(channel).Timestamps;
			if ~isempty(clusters)
				spikes = spikes(ismember(obj.Spikes(channel).Cluster.Classes, clusters));
			end

			numTrials = length(event);
			centers = flip(extendedWindow:-spikeRateWindow/1000:-trialLength);
			centers = centers(2:end);
			% centers = centers(2:end) - spikeRateWindow/2000;
			spikeRate = NaN(numTrials, length(centers));

			for iTrial = 1:numTrials
				thisEdges = flip((event(iTrial) + extendedWindow):(-spikeRateWindow/1000):(event(iTrial) - trialLength));
				thisSpikeRate = histcounts(spikes, thisEdges);
				thisSpikeRate = 1000*thisSpikeRate/spikeRateWindow;
				spikeRate(iTrial, :) = thisSpikeRate;
			end

			meanSpikeRate = mean(spikeRate, 1);

			varargout = {meanSpikeRate, centers, numTrials, spikeRate, spikes, event, reference};
		end

		function varargout = PSTHistCounts(obj, channel, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addParameter(p, 'Clusters', [], @isnumeric);
			addParameter(p, 'ExtendedWindow', [-1, 1], @isnumeric); % [before trainOn, after trainOff]
			addParameter(p, 'SpikeRateWindow', 10, @isnumeric); % in ms
			parse(p, channel, varargin{:});
			channel 		= p.Results.Channel;
			clusters 		= p.Results.Clusters;
			extendedWindow 	= p.Results.ExtendedWindow;
			spikeRateWindow = p.Results.SpikeRateWindow;

			cueOn = sort(obj.DigitalEvents.CueOn);
			pulseOn = sort(obj.DigitalEvents.StimOn);
			pulseOff = sort(obj.DigitalEvents.StimOff);

			% Get spikes between first pulse start and last pulse end
			[cueOnStimTrials, trainOn] = TetrodeRecording.FindFirstInTrial(cueOn, pulseOn);
			[~, trainOff] = TetrodeRecording.FindLastInTrial(cueOn, pulseOff);

			if (length(trainOn) ~= length(trainOff))
				error('Something is wrong, num of trainOff events is different from trainOn events')
			end

			% For each Train, register the stimOn, stimOff events within
			trainEdges = reshape([trainOn(:)'; trainOff(:)'], [1, numel(trainOn) + numel(trainOff)]);
			[numPulsesInTrain, ~, pulseInTrain] = histcounts(pulseOn, trainEdges);
			pulseInTrain = (pulseInTrain + 1)/2; % Which train the pulse is in
			numPulsesInTrain = numPulsesInTrain(1:2:end); % How many pulses are in each train
			trainLength = trainOff - trainOn;
			trainLength = round(trainLength*100)/100; % How long trains are, rounded to nearest 0.01s

			% Convert session time into train time
			pulseOnRel = pulseOn - trainOn(pulseInTrain);
			pulseOffRel = pulseOff - trainOn(pulseInTrain);

			% Filter spikes by cluster
			spikes 	= obj.Spikes(channel).Timestamps;
			if ~isempty(clusters)
				spikes 	= spikes(ismember(obj.Spikes(channel).Cluster.Classes, clusters));
			end			

			% Classify trains by two numbers: length of train (rounded to 10 ms) and numPulsesInTrain
			[trainTypeID, ~, trainType] = unique(trainLength*1000 + numPulsesInTrain);

			PSTH = struct([]);
			% For each train type, calculate mean firing rate (PSTH), stimOn/Off times
			for iTrainType = 1:length(trainTypeID)
				ThisPSTH.TrainType = trainTypeID(iTrainType);
				firstTrainThisType = find(trainType == iTrainType, 1);
				ThisPSTH.TrainLength = trainLength(firstTrainThisType);
				ThisPSTH.NumPulses = numPulsesInTrain(firstTrainThisType);
				ThisPSTH.PulseOn = pulseOnRel(pulseInTrain == firstTrainThisType); % When do pulses come on for this type of stim train
				ThisPSTH.PulseOff = pulseOffRel(pulseInTrain == firstTrainThisType); % When do pulses go off for this type of stim train

				% Average spike rates for all trains in this train type
				trainsThisType = find(trainType == iTrainType);
				numTrainsThisType = length(trainsThisType);

				% 5 repetitions or less is too few, discard
				if (numTrainsThisType < 5)
					continue
				end

				ThisPSTH.NumTrains = numTrainsThisType;
				% Find binned spike rates from each train belonging to this type, then average them
				relEdgesThisType = extendedWindow(1):(spikeRateWindow/1000):(trainLength(firstTrainThisType) + extendedWindow(2));
				relCentersThisType = (relEdgesThisType(1:end - 1) + relEdgesThisType(2:end))/2;
				spikeRateThisType = NaN(length(trainsThisType), length(relCentersThisType));
				for iTrainRel = 1:length(trainsThisType)
					iTrain = trainsThisType(iTrainRel);
					thisEdges = (trainOn(iTrain) + extendedWindow(1)):(spikeRateWindow/1000):(trainOff(iTrain) + extendedWindow(2));
					thisSpikeRate = histcounts(spikes, thisEdges);
					thisSpikeRate = 1000*thisSpikeRate/spikeRateWindow;
					spikeRateThisType(iTrain, 1:length(thisSpikeRate)) = thisSpikeRate;
				end
				spikeRateThisType = nanmean(spikeRateThisType, 1);
				ThisPSTH.SpikeRate = spikeRateThisType;
				ThisPSTH.Timestamps = relEdgesThisType(1:end-1);

				if (isempty (PSTH))
					PSTH = ThisPSTH;
				else
					PSTH = [PSTH, ThisPSTH];
				end
			end

			varargout = {PSTH};
		end

		function PlotAllChannels(obj, varargin)
			p = inputParser;
			addParameter(p, 'Channels', [], @isnumeric);
			addParameter(p, 'PercentShown', 5, @isnumeric); % What percentage of waveforms are plotted (0 - 100)
			addParameter(p, 'MaxShown', 200, @isnumeric);
			addParameter(p, 'Fontsize', 8, @isnumeric);
			addParameter(p, 'PlotMethod', 'all', @ischar); % 'all', 'mean'
			addParameter(p, 'YLim', 'auto', @(x) isnumeric(x) || ischar(x)); % [-200, 200], or 'auto'
			parse(p, varargin{:});
			channels 		= p.Results.Channels;
			percentShown 	= p.Results.PercentShown;
			maxShown 		= p.Results.MaxShown;
			fontSize 		= p.Results.Fontsize;
			plotMethod 		= p.Results.PlotMethod;
			yRange 			= p.Results.YLim;

			if isempty(channels)
				channels = [obj.Spikes.Channel];
            end
            nChannels = max(channels);

			expName = obj.GetExpName();

			hFigure	= figure('Units', 'Normalized', 'OuterPosition', [0, 0, 1, 1], 'Name', expName, 'DefaultAxesFontSize', fontSize);
			% hFigure	= uifigure(Units='pixels', Position=[0 50 1920 1080-100], Name=expName, DefaultAxesFontSize=fontSize);
			hFigure.UserData.SelectedChannels = false(nChannels, 1);
			hAxes = gobjects(1, nChannels);
            hLayout = tiledlayout(hFigure, 8, 16);

            % Create context menu (common to all channels, mark for delete, reorder, merge)
            cm = uicontextmenu(hFigure);
            uimenu(cm, 'Text', 'Quick Inspect', 'MenuSelectedFcn', @obj.PlotAllChannels_OnInspect, 'Accelerator', 'F');
            m0 = uimenu(cm, 'Text', 'Inspect');
            uimenu(m0, 'Text', 'Spikes', 'MenuSelectedFcn', {@obj.PlotAllChannels_OnInspect, 'JustSpikess'});
            uimenu(m0, 'Text', 'Press (Spontaneous)', 'MenuSelectedFcn', {@obj.PlotAllChannels_OnInspect, 'Press (Spontaneous)'});
            uimenu(m0, 'Text', 'Press/Stim', 'MenuSelectedFcn', {@obj.PlotAllChannels_OnInspect, 'Press/Stim'});
            uimenu(m0, 'Text', 'Lick/Stim', 'MenuSelectedFcn', {@obj.PlotAllChannels_OnInspect, 'Lick/Stim'});
            uimenu(m0, 'Text', 'Press/Lick', 'MenuSelectedFcn', {@obj.PlotAllChannels_OnInspect, 'Press/Lick'});
            uimenu(m0, 'Text', 'Press/Lick (Spontaneous)', 'MenuSelectedFcn', {@obj.PlotAllChannels_OnInspect, 'Press/Lick (Spontaneous)'});
            uimenu(m0, 'Text', 'Stim1/Stim2', 'MenuSelectedFcn', {@obj.PlotAllChannels_OnInspect, 'Stim1/Stim2'});
            uimenu(m0, 'Text', 'StimTwoColor', 'MenuSelectedFcn', {@obj.PlotAllChannels_OnInspect, 'StimTwoColor'});
            uimenu(m0, 'Text', 'Press/Lick/Stim1', 'MenuSelectedFcn', {@obj.PlotAllChannels_OnInspect, 'Press/Lick/Stim1'});
            uimenu(m0, 'Text', 'Press/Lick/Stim1/Stim2', 'MenuSelectedFcn', {@obj.PlotAllChannels_OnInspect, 'Press/Lick/Stim1/Stim2'});
            m1 = uimenu(cm, 'Text', 'Delete Channel', 'MenuSelectedFcn', @obj.PlotAllChannels_OnDeleteChn, 'Separator', true, 'Accelerator', 'D');
            m2 = uimenu(cm, 'Text', 'Delete Clusters...', 'MenuSelectedFcn', @obj.PlotAllChannels_OnDeleteClusters, 'Separator', true, 'Accelerator', 'X');
            m3 = uimenu(cm, 'Text', 'Merge Clusters...', 'MenuSelectedFcn', @obj.PlotAllChannels_OnMergeClusters, 'Accelerator', 'C');
            m4 = uimenu(cm, 'Text', 'Reorder Clusters...', 'MenuSelectedFcn', @obj.PlotAllChannels_OnReorderClusters, 'Accelerator', 'R');
            m5 = uimenu(cm, 'Text', 'Execute', 'MenuSelectedFcn', @obj.PlotAllChannels_OnExecute, 'Separator', true, 'Accelerator', 'E');
            m6 = uimenu(cm, 'Text', 'Execute All', 'MenuSelectedFcn', @obj.PlotAllChannels_OnExecuteAll);
            cm.ContextMenuOpeningFcn = {@obj.PlotAllChannels_OnContextMenuOpened, m1, m2, m3, m4};
            
            
			for iChannel = channels
				if isempty(obj.Spikes(iChannel).Waveforms)
					continue
				end

				% hAxes(iChannel)	= subplot(8, 16, iChannel - channels(1) + 1);
                hAxes(iChannel) = axes(hLayout);
                hAxes(iChannel).Layout.Tile = iChannel - channels(1) + 1;
                hAxes(iChannel).ContextMenu = cm;
                obj.PlotAllChannels_PlotSingle(hAxes(iChannel), iChannel, p)
                % hAxes(iChannel).InteractionOptions.PanSupported = false;
                % hAxes(iChannel).InteractionOptions.ZoomSupported = false;
                % hAxes(iChannel).InteractionOptions.RotateSupported = false;
                % hAxes(iChannel).InteractionOptions.DatatipsSupported = false;
                % hAxes(iChannel).InteractionOptions.BrushSupported = false;
                hAxes(iChannel).Toolbar.Visible = false;
            end
            title(hLayout, expName, Interpreter='none')
        end
    end
    
    methods (Access = {})
        function PlotAllChannels_PlotSingle(obj, ax, channel, p)
            if nargin < 4
                percentShown 	= 5;
                maxShown 		= 200;
                fontSize 		= 8;
                plotMethod 		= 'mean';
                yRange 			= 'auto';
            else
                percentShown 	= p.Results.PercentShown;
                maxShown 		= p.Results.MaxShown;
                fontSize 		= p.Results.Fontsize;
                plotMethod 		= p.Results.PlotMethod;
                yRange 			= p.Results.YLim;
            end
            
            cm = ax.ContextMenu;
            cla(ax, 'reset');
            ax.ContextMenu = cm;
            ax.Tag = 'Channel';
            ax.UserData.Channel = channel;
            ax.UserData.ToDelete = false;
            ax.UserData.ToDeleteClusters = [];
            ax.UserData.ToMerge = [];
            ax.UserData.ToReorder = [];
            ax.ButtonDownFcn = @obj.PlotAllChannels_OnAxesClicked;            
            % xlabel(ax, 'Time (ms)');
            % ylabel(ax, 'Voltage (\muV)');
            title(ax, sprintf('%i', channel));
            clusterID = obj.Spikes(channel).Cluster.Classes;
            for iCluster = unique(nonzeros(clusterID))'
                [thisColor, thisStyle] = TetrodeRecording.GetColorAndStyle(iCluster);
                thisWaveforms = obj.Spikes(channel).Waveforms(clusterID==iCluster, :);
                t = obj.Spikes(channel).WaveformTimestamps;
                switch lower(plotMethod)
                    case 'all'
                        thisWaveforms = thisWaveforms(1:ceil(100/percentShown):end, :);
                        if size(thisWaveforms, 1) > maxShown
                            thisWaveforms = thisWaveforms(randperm(size(thisWaveforms, 1), maxShown), :);
                        end
                        line(ax, t, thisWaveforms, 'LineStyle', thisStyle, 'Color', thisColor);
                    case 'mean'
                        thisMean = mean(thisWaveforms, 1);
                        thisUp = prctile(thisWaveforms, 95, 1);
                        thisDown = prctile(thisWaveforms, 5, 1);
                        line(ax, t, thisMean, 'LineStyle', thisStyle, 'Color', thisColor);
                        patch(ax, [t, t(end:-1:1)], [thisDown, thisUp(end:-1:1)], thisColor,...
                            'FaceAlpha', 0.15, 'EdgeColor', 'none');
                end
            end
            ylim(ax, yRange);
            sr = length(obj.Spikes(channel).Timestamps) / (obj.Spikes(channel).Timestamps(end) - obj.Spikes(channel).Timestamps(1));
            text(ax, t(end), ax.YLim(2), sprintf('%.1f', sr), HorizontalAlignment='right', VerticalAlignment='top')
        end
        
        function PlotAllChannels_OnContextMenuOpened(obj, src, event, m1, m2, m3, m4)
            ax = src.Parent.CurrentAxes;
            % channel = ax.UserData.Channel;
            
            m1.Checked = ax.UserData.ToDelete;
            
            m2.Checked = ~isempty(ax.UserData.ToDeleteClusters);
            if isempty(ax.UserData.ToDeleteClusters)
                m2.Text = 'Delete Clusters...';
            else
                m2.Text = sprintf('Delete Clusters (%s)...', num2str(ax.UserData.ToDeleteClusters));
            end
            
            m3.Checked = ~isempty(ax.UserData.ToMerge);
            if isempty(ax.UserData.ToMerge)
                m3.Text = 'Merge Clusters...';
            else
                m3.Text = sprintf('Merge Clusters (%s)...', num2str(ax.UserData.ToMerge));
            end
            
            m4.Checked = ~isempty(ax.UserData.ToReorder);
            if isempty(ax.UserData.ToReorder)
                m4.Text = 'Reorder Clusters...';
            else
                m4.Text = sprintf('Reorder Clusters (%s)...', num2str(ax.UserData.ToReorder));
            end
            
        end
        
        function axes = PlotAllChannels_GetAxes(obj, fig, channels)
            if nargin < 3
                channels = [];
            end
            
            axes = findobj(fig.Children, '-depth', 1, 'type', 'axes', 'Tag', 'Channel');
            
            if ~isempty(channels)
                figChannels = {axes.UserData};
                figChannels = cellfun(@(x) x.Channel, figChannels);
                axes = axes(ismember(figChannels, channels));
            end
        end
        
        function PlotAllChannels_OnQuickInspect(obj, src, event)
            fig = src.Parent.Parent;            
            % Default to StimTwoColor
            if isfield(fig.UserData, 'LastInspectMode') && ~isempty(fig.UserData.LastInspectMode)
                mode = fig.UserData.LastInspectMode;    
            else
                mode = 'StimTwoColor';
            end

            obj.PlotAllChannels_OnInspect(src, event, mode)
        end

        function PlotAllChannels_OnInspect(obj, src, event, mode)
            if nargin < 4
                if isfield(obj.UserData, 'QuickInspectMode')
                    mode = obj.UserData.QuickInspectMode;
                else
                    mode = 'JustSpikes';
                end
            end
            obj.UserData.QuickInspectMode = mode;

            fig = src;
            while ~isgraphics(fig, 'Figure')
                fig = fig.Parent;
            end
            ax = fig.CurrentAxes;
            channel = ax.UserData.Channel;
            
            switch mode
                case 'JustSpikes'
                    obj.PlotChannel(channel, JustSpikes=true);                    
                case 'Press (Spontaneous)'
                    obj.PlotChannel(channel, 'Reference', 'TRIAL_START', 'Event', 'PressOn', 'Exclude', '', 'Event2', '', 'Exclude2', '', 'RasterXLim', [-6, 1], 'ExtendedWindow', [-0, 1], 'WaveformYLim', [-200, 200], 'PlotStim', false, 'Bins', 3);
                case 'Press/Stim'
                    obj.PlotChannel(channel, 'Reference', 'CueOn', 'Event', 'PressOn', 'Exclude', 'LickOn', 'Event2', '', 'Exclude2', '', 'RasterXLim', [-6, 1], 'ExtendedWindow', [-1, 1], 'WaveformYLim', [-200, 200], 'PlotStim', true);
                case 'Lick/Stim'
                    obj.PlotChannel(channel, 'Reference', 'CueOn', 'Event', 'LickOn', 'Exclude', 'PressOn', 'Event2', '', 'Exclude2', '', 'RasterXLim', [-6, 1], 'ExtendedWindow', [-1, 1], 'WaveformYLim', [-200, 200], 'PlotStim', true);
                case 'Press/Lick'
                    obj.PlotChannel(channel, 'Reference', 'CueOn', 'Event', 'PressOn', 'Exclude', 'LickOn', 'Event2', 'LickOn', 'Exclude2', 'PressOn', 'RasterXLim', [-6, 1], 'ExtendedWindow', [-1, 1], 'WaveformYLim', [-200, 200], 'PlotStim', false);
                case 'Press/Lick (Spontaneous)'
                    if ~isfield(obj.DigitalEvents, 'TimeoutOn')
                        obj.PlotChannel(channel, 'Reference', 'PressOff', 'Event', 'PressOn', 'Exclude', 'LickOn', 'Reference2', 'LickOff', 'Event2', 'LickOn', 'Exclude2', 'PressOn', 'RasterXLim', [-6, 1], 'ExtendedWindow', [0, 0], 'WaveformYLim', [-200, 200], 'PlotStim', false);                    
                    else
                        obj.PlotChannel(channel, 'Reference', 'TimeoutOn', 'Event', 'PressOn', 'Exclude', 'LickOn', 'Reference2', 'TimeoutOn', 'Event2', 'LickOn', 'Exclude2', 'PressOn', 'RasterXLim', [-6, 1], 'ExtendedWindow', [0, 0], 'WaveformYLim', [-200, 200], 'PlotStim', false);                    
                    end
                case 'Stim1/Stim2'
                    obj.PlotChannel(channel, PlotStimBlue=true, PlotStimOrange=true, ExtendedWindow=[-0.25, 0.5]); % Legacy, only used for Sep2023 experiments
                case 'StimTwoColor'
                    obj.PlotChannel(channel, TwoColorExperiment=true, ExtendedWindow=[-0.1, 0.5]);
                case 'Press/Lick/Stim1'
                    obj.PlotChannel(channel, Reference='TimeoutOn', Event='PressOn', Exclude='LickOn', ...
                        Reference2='TimeoutOn', Event2='LickOn', Exclude2='PressOn', ...
                        Reference3='LaserModBlueOn', Event3='LaserModBlueOff', Exclude3='', ...
                        RasterXLim=[-6, 1; -6, 1; -2, 5], ExtendedWindow=[0, 1; 0, 1; -1, 1], WaveformYLim=[-200, 200], PlotStim=false);
                case 'Press/Lick/Stim1/Stim2'
                    obj.PlotChannel(channel, Reference='TimeoutOn', Event='PressOn', Exclude='LickOn', ...
                        Reference2='TimeoutOn', Event2='LickOn', Exclude2='PressOn', ...
                        Reference3='LiveOpto1On', Event3='LiveOpto1Off', Exclude3='', ...
                        Reference4='LiveOpto2On', Event4='LiveOpto2Off', Exclude4='', ...
                        RasterXLim=[-6, 1; -6, 1; -2, 5; -2, 5], ExtendedWindow=[0, 1; 0, 1; -1, 1; -1, 1], WaveformYLim=[-200, 200], PlotStim=false);
            end
            fig.UserData.LastInspectMode = mode;
        end
        
        function PlotAllChannels_OnDeleteChn(obj, src, event, ax)
            if ~isempty(obj.SelectedChannels) && ~isempty(src)
                fig = src.Parent.Parent;
                axes = obj.PlotAllChannels_GetAxes(fig, obj.SelectedChannels);
                for i = 1:length(axes)
                    obj.PlotAllChannels_OnDeleteChn([], [], axes(i));
                end
                return
            end
            
            if nargin < 4
                ax = src.Parent.Parent.CurrentAxes;
            end
            
            if ~ax.UserData.ToDelete
                ax.UserData.ToDelete = true;
                set(ax.Children, 'Visible', false);
            else
                ax.UserData.ToDelete = false;
                set(ax.Children, 'Visible', true);
            end
        end
        
        function PlotAllChannels_OnDeleteClusters(obj, src, event)
            ax = src.Parent.Parent.CurrentAxes;
            channel = ax.UserData.Channel;
            
			liststr = cellfun(@num2str, num2cell(unique(obj.Spikes(channel).Cluster.Classes)), 'UniformOutput', false);

			[clusters, ok] = listdlg(...
				'PromptString', 'Delete clusters:',...
				'SelectionMode', 'multiple',...
				'OKString', 'Delete',...
				'ListString', liststr,...
				'InitialValue', [],...
				'ListSize', [250, 150]);

			if (ok && ~isempty(clusters))
				clusters = cellfun(@str2num, liststr(clusters));
				% Replot clusters
				ax.UserData.ToDeleteClusters = clusters;
            else
                ax.UserData.ToDeleteClusters = [];
            end
        end
        
        function PlotAllChannels_OnMergeClusters(obj, src, event)
            ax = src.Parent.Parent.CurrentAxes;
            channel = ax.UserData.Channel;
            
			liststr = cellfun(@num2str, num2cell(unique(obj.Spikes(channel).Cluster.Classes)), 'UniformOutput', false);

			[clusters, ok] = listdlg(...
				'PromptString', 'Merge clusters:',...
				'SelectionMode', 'multiple',...
				'OKString', 'Merge',...
				'ListString', liststr,...
				'InitialValue', [],...
				'ListSize', [250, 150]);

			if (ok && ~isempty(clusters))
				clusters = cellfun(@str2num, liststr(clusters));
				ax.UserData.ToMerge = clusters;
            else
                ax.UserData.ToMerge = [];
            end
        end
        
        function PlotAllChannels_OnReorderClusters(obj, src, event)
            ax = src.Parent.Parent.CurrentAxes;
            channel = ax.UserData.Channel;
            
            cluster = unique(obj.Spikes(channel).Cluster.Classes);

            answer = inputdlg('Enter new cluster order:', 'Reorder', [1, 50], {num2str(flip(cluster))});

			if ~isempty(answer)
				ax.UserData.ToReorder = str2num(answer{1});
            else
                ax.UserData.ToReorder = [];
            end
        end
        
		function PlotAllChannels_OnAxesClicked(obj, ax, event)
            if event.Button == 1 % 1, 2, 3 (LMB, MMB, RMB click)
                obj.PlotAllChannels_SelectChannel(ax, true);
            elseif event.Button == 2
                obj.PlotAllChannels_SelectChannel(ax, false);
            end
        end
        
        function PlotAllChannels_SelectChannel(obj, ax, select)
			channel = ax.UserData.Channel;
            fig = ax.Parent;
            
            if select
                fig.UserData.SelectedChannels(channel) = true;
                ax.Box 						= 'on';
                ax.LineWidth 				= 2;
                ax.XColor 					= 'r';
                ax.YColor 					= 'r';
                ax.Title.Color 				= 'r';
                ax.TitleFontSizeMultiplier 	= 1.6;
                obj.SelectedChannels = transpose(find(fig.UserData.SelectedChannels));
                ax.Selected = true;
            else
                fig.UserData.SelectedChannels(channel) = false;
                ax.Box 						= 'off';
                ax.LineWidth 				= 0.5;
                ax.XColor 					= 'k';
                ax.YColor 					= 'k';
                ax.Title.Color 				= 'k';
                ax.TitleFontSizeMultiplier 	= 1.1;
                obj.SelectedChannels = transpose(find(fig.UserData.SelectedChannels));
                ax.Selected = false;
            end
        end
        
        function PlotAllChannels_Execute(obj, ax)
            if ~isfield(ax.UserData, 'Channel')
                return
            end
            channel = ax.UserData.Channel;
            
            % Delete Channel
            if ax.UserData.ToDelete
				% Delete channel
				for field = fieldnames(obj.Spikes)'
					obj.Spikes(channel).(field{1}) = [];
                end
                delete(ax)
                return
            end

            if isempty(obj.Spikes(channel).Channel)
                delete(ax)
                return
            end
            % Delete cluster
            if ~isempty(ax.UserData.ToDeleteClusters)
                % Delete cluster
                obj.ClusterRemove(channel, ax.UserData.ToDeleteClusters);
                obj.PlotAllChannels_PlotSingle(ax, channel)
                return
            end
            
            % Merge cluster
            if ~isempty(ax.UserData.ToMerge)
                clusters = ax.UserData.ToMerge;
                allClusters = unique(obj.Spikes(channel).Cluster.Classes);
                mergeList = [num2cell(allClusters(~ismember(allClusters, clusters))), {clusters}];
                obj.ClusterMerge(channel, mergeList);
            end
            
            % Reorder cluster
            if ~isempty(ax.UserData.ToReorder)
                obj.SpikeClusterReorder(channel, ax.UserData.ToReorder);
            end
            
            obj.PlotAllChannels_PlotSingle(ax, channel)
        end
        
        function PlotAllChannels_OnExecute(obj, src, event)
            ax = src.Parent.Parent.CurrentAxes;
            obj.PlotAllChannels_Execute(ax)
        end
        
        function PlotAllChannels_OnExecuteAll(obj, src, event)
            fig = src.Parent.Parent;
            axes = obj.PlotAllChannels_GetAxes(fig);
            
            for i = 1:length(axes)
                obj.PlotAllChannels_Execute(axes(i))
            end
        end
        
    end
        
    methods
		%% PlotUnit: Plot a single unit
		function varargout = PlotUnitSimple(obj, channel, unit, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addRequired(p, 'Unit', @isnumeric);
			addParameter(p, 'Reference', 'CueOn', @ischar);
			addParameter(p, 'Event', 'PressOn', @ischar);
			addParameter(p, 'Exclude', 'LickOn', @ischar);
			addParameter(p, 'Bins', 3, @isnumeric);
			addParameter(p, 'BinMethod', 'percentile', @ischar);
			addParameter(p, 'SpikeRateWindow', 100, @isnumeric);
			addParameter(p, 'RasterXLim', [-5, 0], @isnumeric);
			addParameter(p, 'RasterXLimStim', [-0.5, 0.5], @isnumeric);
			addParameter(p, 'PlotType', 'Raster', @ischar); % 'Raster', 'PETH'
			addParameter(p, 'AlignTo', 'Event', @ischar);
			addParameter(p, 'Position', [0, 0, 0.5, 1], @isnumeric);

			parse(p, channel, unit, varargin{:});
			iChannel 			= p.Results.Channel;
			iUnit 				= p.Results.Unit;
			reference 			= p.Results.Reference;
			event 				= p.Results.Event;
			exclude 			= p.Results.Exclude;
			bins 				= p.Results.Bins;
			binMethod 			= p.Results.BinMethod;
			spikeRateWindow 	= p.Results.SpikeRateWindow;
			rasterXLim 			= p.Results.RasterXLim;
			rasterXLimStim 		= p.Results.RasterXLimStim;

			if ~isempty(obj.SelectedChannels)
				iChannelDisp = obj.SelectedChannels(iChannel);
			else
				iChannelDisp = iChannel;
			end

			hFigure = figure('Units', 'Normalized', 'Position', p.Results.Position, 'GraphicsSmoothing', 'on');
			hAx1 = subplot(2,1,1);
			hAx2 = subplot(2,1,2);

			switch lower(p.Results.PlotType)
				case 'raster'
					obj.Raster(iChannel, reference, event, exclude,...
						'Clusters', iUnit, 'XLim', rasterXLim, 'Ax', hAx1, 'ExtendedWindow', [-2, 2],...
						'AlignTo', p.Results.AlignTo);
				case 'peth'
					obj.PETH(iChannel, reference, event, exclude,...
						'Clusters', iUnit, 'XLim', rasterXLim, 'Ax', hAx1, 'ExtendedWindow', [-2, 2],...
						'Bins', bins, 'BinMethod', binMethod, 'SpikeRateWindow', spikeRateWindow);
			end

			obj.RasterStim(iChannel, 'Clusters', iUnit, 'Ax', hAx2, 'XLim', rasterXLimStim);

			expName = obj.GetExpName();				
			displayName = [expName, ' (Channel ', num2str(iChannelDisp), ' Unit ', num2str(iUnit), ')'];
			hTitle = suptitle(displayName);

			title(hAx1, 'Lever Press')
			title(hAx2, 'Opto stim')

			varargout = {hFigure, hAx1, hAx2, hTitle};
        end

		function varargout = PlotUnitSimple_TwoEvents(obj, channel, unit, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addRequired(p, 'Unit', @isnumeric);
			addParameter(p, 'Reference', 'CueOn', @ischar);
			addParameter(p, 'Event', 'PressOn', @ischar);
			addParameter(p, 'Exclude', 'LickOn', @ischar);
			addParameter(p, 'Event2', 'LickOn', @ischar);
			addParameter(p, 'Exclude2', 'PressOn', @ischar);
			addParameter(p, 'Bins', 3, @isnumeric);
			addParameter(p, 'BinMethod', 'percentile', @ischar);
			addParameter(p, 'SpikeRateWindow', 100, @isnumeric);
			addParameter(p, 'RasterXLim', [-5, 2], @isnumeric);
			addParameter(p, 'PlotType', 'Raster', @ischar); % 'Raster', 'PETH'
			addParameter(p, 'AlignTo', 'Event', @ischar);
			addParameter(p, 'Position', [0, 0, 0.5, 1], @isnumeric);
            addParameter(p, 'LeaveSpaceForAnnotation', false, @islogical);

			parse(p, channel, unit, varargin{:});
			iChannel 			= p.Results.Channel;
			iUnit 				= p.Results.Unit;
			reference 			= p.Results.Reference;
			event 				= p.Results.Event;
			exclude 			= p.Results.Exclude;
			event2 				= p.Results.Event2;
			exclude2 			= p.Results.Exclude2;
			bins 				= p.Results.Bins;
			binMethod 			= p.Results.BinMethod;
			spikeRateWindow 	= p.Results.SpikeRateWindow;
			rasterXLim 			= p.Results.RasterXLim;
			leaveSpaceForAnnotation = p.Results.LeaveSpaceForAnnotation;

			if ~isempty(obj.SelectedChannels)
				iChannelDisp = obj.SelectedChannels(iChannel);
			else
				iChannelDisp = iChannel;
			end

			hFigure = figure('Units', 'Normalized', 'Position', p.Results.Position, 'GraphicsSmoothing', 'on');
            if leaveSpaceForAnnotation
                hAx1 = subplot(3,1,1);
                hAx2 = subplot(3,1,2);
            else
                hAx1 = subplot(2,1,1);
                hAx2 = subplot(2,1,2);
            end

			switch lower(p.Results.PlotType)
				case 'raster'
					obj.Raster(iChannel, reference, event, exclude,...
						'Clusters', iUnit, 'XLim', rasterXLim, 'Ax', hAx1, 'ExtendedWindow', [-2, 2],...
						'AlignTo', p.Results.AlignTo);
					obj.Raster(iChannel, reference, event2, exclude2,...
						'Clusters', iUnit, 'XLim', rasterXLim, 'Ax', hAx2, 'ExtendedWindow', [-2, 2],...
						'AlignTo', p.Results.AlignTo);
				case 'peth'
					obj.PETH(iChannel, reference, event, exclude,...
						'Clusters', iUnit, 'XLim', rasterXLim, 'Ax', hAx1, 'ExtendedWindow', [-2, 2],...
						'Bins', bins, 'BinMethod', binMethod, 'SpikeRateWindow', spikeRateWindow);
					obj.PETH(iChannel, reference, event2, exclude2,...
						'Clusters', iUnit, 'XLim', rasterXLim, 'Ax', hAx2, 'ExtendedWindow', [-2, 2],...
						'Bins', bins, 'BinMethod', binMethod, 'SpikeRateWindow', spikeRateWindow);
			end

			expName = obj.GetExpName();				
			displayName = [expName, ' (Channel ', num2str(iChannelDisp), ' Unit ', num2str(iUnit), ')'];
			hTitle = suptitle(displayName);

			title(hAx1, event)
			title(hAx2, event2)

			varargout = {hFigure, hAx1, hAx2, hTitle};
		end

		% PlotChannel(iChannel, 'Reference', reference, 'Event', event, 'Exclude', exclude, 'Clusters', clusters, 'ReferenceCluster', referenceCluster, 'WaveformWindow', waveformWindow, 'ExtendedWindow', extendedWindow, 'MinTrialLength', minTrialLength, 'Bins', bins, 'BinMethod', binMethod, 'SpikeRateWindow', spikeRateWindow, 'RasterXLim', rasterXLim, 'WaveformYLim', waveformYLim, 'FontSize', fontSize, 'PrintMode', printMode, 'FrameRate', frameRate, 'Fig', hFigure)
		function varargout = PlotChannel(obj, channel, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addParameter(p, 'Reference', 'CueOn', @ischar);
			addParameter(p, 'Event', 'PressOn', @ischar);
			addParameter(p, 'Exclude', 'LickOn', @ischar);
			addParameter(p, 'Reference2', '', @ischar);
			addParameter(p, 'Event2', '', @ischar);
            addParameter(p, 'Exclude2', '', @ischar);
            addParameter(p, 'Reference3', '', @ischar);
            addParameter(p, 'Event3', '', @ischar);
            addParameter(p, 'Exclude3', '', @ischar);
            addParameter(p, 'Reference4', '', @ischar);
            addParameter(p, 'Event4', '', @ischar);
            addParameter(p, 'Exclude4', '', @ischar);
			addParameter(p, 'Clusters', [], @isnumeric);
			addParameter(p, 'ReferenceCluster', [], @isnumeric);
			addParameter(p, 'WaveformWindow', [], @isnumeric);
			addParameter(p, 'ExtendedWindow', [0, 0], @isnumeric);
			addParameter(p, 'MinTrialLength', 0.5, @isnumeric);
			addParameter(p, 'Bins', 1, @isnumeric);
			addParameter(p, 'BinMethod', 'percentile', @ischar);
			addParameter(p, 'SpikeRateWindow', 100, @isnumeric);
			addParameter(p, 'RasterXLim', [], @isnumeric);
			addParameter(p, 'WaveformYLim', 'auto', @(x) isnumeric(x) || ischar(x)); % [-200, 200], 'auto', []
			addParameter(p, 'FontSize', 8, @isnumeric);
			addParameter(p, 'PrintMode', false, @islogical);
			addParameter(p, 'FrameRate', 0, @isnumeric);
			addParameter(p, 'PlotStim', false, @islogical);
			addParameter(p, 'PlotPETH', true, @islogical);
            addParameter(p, 'PlotStimBlue', false, @islogical);
            addParameter(p, 'PlotStimOrange', false, @islogical);
            addParameter(p, 'TwoColorExperiment', false, @islogical)
            addParameter(p, 'JustSpikes', false, @islogical);
			addParameter(p, 'Fig', []);
			parse(p, channel, varargin{:});
			iChannel 			= p.Results.Channel;
			reference 			= p.Results.Reference;
			event 				= p.Results.Event;
			exclude 			= p.Results.Exclude;
			reference2 			= p.Results.Reference2;
			event2 				= p.Results.Event2;
            exclude2 			= p.Results.Exclude2;
            reference3 			= p.Results.Reference3;
            event3 				= p.Results.Event3;
            exclude3 			= p.Results.Exclude3;
            reference4 			= p.Results.Reference4;
            event4 				= p.Results.Event4;
            exclude4 			= p.Results.Exclude4;
			clusters 			= p.Results.Clusters;
			referenceCluster	= p.Results.ReferenceCluster;
			waveformWindow 		= p.Results.WaveformWindow;
			extendedWindow 		= p.Results.ExtendedWindow;
			minTrialLength 		= p.Results.MinTrialLength;
			bins 				= p.Results.Bins;
			binMethod 			= p.Results.BinMethod;
			spikeRateWindow 	= p.Results.SpikeRateWindow;
			rasterXLim 			= p.Results.RasterXLim;
			waveformYLim		= p.Results.WaveformYLim;
			fontSize 			= p.Results.FontSize;
			printMode 			= p.Results.PrintMode;
			frameRate 			= p.Results.FrameRate;
			plotStim 			= p.Results.PlotStim;
			plotStimBlue 		= p.Results.PlotStimBlue;
			plotStimOrange 		= p.Results.PlotStimOrange;
            plotPETH            = p.Results.PlotPETH;
            isTCE               = p.Results.TwoColorExperiment;
			h.Figure 			= p.Results.Fig;

			allChannels = [obj.Spikes.Channel];
			if isempty(iChannel)
				iChannel = allChannels(1);
			end

            nRasters = 1;
            if ~isempty(event2) || plotStim || (plotStimBlue && plotStimOrange)
                nRasters = 2;
            end
            if ~isempty(event3)
                nRasters = nRasters + 1;
            end
            if ~isempty(event4)
                nRasters = nRasters + 1;
            end

			xRatio 	= 0.2;
			yRatio 	= 0.6;
			xMargin = 0.02;
			yMargin = 0.03;
			fMargin = 0.04;
			buttonWidth = 0.04;
			buttonHeight = 0.025;
			buttonXSpacing = 0.006;
			buttonYSpacing = 0.0075;
			hUp 	= (1 - 2*fMargin)*yRatio - 2*yMargin;
			hUpHalf = (hUp - 2*yMargin)/2;
			hDown 	= (1 - 2*fMargin)*(1 - yRatio) - 2*yMargin;
			hHalf 	= (1 - 2*fMargin - 5*yMargin)*0.5;
            hThird  = (1 - 2*fMargin - 7*yMargin)/3;
            hQuarter = (1 - 2*fMargin - 9*yMargin)/4;
			w 		= 1 - 2*fMargin - 2*xMargin;
			wLeft	= (1 - 2*fMargin)*xRatio - 2*xMargin;
			wRight	= (1 - 2*fMargin)*(1 - xRatio) - 2*xMargin;

			expName = obj.GetExpName();
			if ~isempty(obj.SelectedChannels)
				iChannelDisp = obj.SelectedChannels(iChannel);
            else
                iChannelDisp = iChannel;
            end
			displayName = sprintf('%s (Channel %d)', expName, iChannelDisp);

			if ~isempty(h.Figure)
				clf(h.Figure)
			else
				h.Figure = figure('Units', 'Normalized', 'OuterPosition', [0, 0, 1, 1], 'GraphicsSmoothing', 'on');
				h.Figure.UserData.PlotMean = true;
				h.Figure.UserData.ReferenceCluster = referenceCluster;
            end
            h.Figure.UserData.PlotRefreshEnabled = true;
			h.Figure.UserData.SelectedSampleIndex = []; % Selectively plot waveforms by sampleIndex. Reset everytime.
			h.Figure.Name = displayName;

			if printMode
				fontSize = 14;
				h.Figure.Units = 'pixels';
				% h.Figure.InnerPosition = [0, 0, 1332, 999];
				h.Figure.InnerPosition = [0, 0, 1776, 999];
			end
			set(h.Figure, 'DefaultAxesFontSize', fontSize);

			h.Waveform 	= subplot('Position', [fMargin + xMargin, fMargin + 5*yMargin + hDown + hUpHalf, wLeft, hUpHalf], 'Tag', 'Waveform');
			h.PCA 		= subplot('Position', [fMargin + xMargin, fMargin + 3*yMargin + hDown, wLeft, hUpHalf], 'Tag', 'PCA');
            h.Raster    = gobjects(nRasters, 1);
            if nRasters <= 2
			    h.Raster(1)	= subplot('Position', [fMargin + xMargin + wLeft + 2*xMargin, fMargin + 3*yMargin + hHalf, wRight, hHalf], 'Tag', 'Raster');
			    if (~isempty(event2) || plotStim || (plotStimBlue && plotStimOrange))
				    h.Raster(2) = subplot('Position', [fMargin + xMargin + wLeft + 2*xMargin, fMargin + yMargin, wRight, hHalf], 'Tag', 'Raster2');
                end
            elseif nRasters == 3
			    h.Raster(1)	= subplot('Position', [fMargin + xMargin + wLeft + 2*xMargin, fMargin + 5*yMargin + hThird*2, wRight, hThird], 'Tag', 'Raster');
			    h.Raster(2) = subplot('Position', [fMargin + xMargin + wLeft + 2*xMargin, fMargin + 3*yMargin + hThird*1, wRight, hThird], 'Tag', 'Raster2');
                h.Raster(3) = subplot('Position', [fMargin + xMargin + wLeft + 2*xMargin, fMargin + 1*yMargin + hThird*0, wRight, hThird], 'Tag', 'Raster3');
            else%if nRasters == 4
			    h.Raster(1)	= subplot('Position', [fMargin + xMargin + wLeft + 2*xMargin, fMargin + 7*yMargin + hQuarter*3, wRight, hQuarter], 'Tag', 'Raster');
			    h.Raster(2) = subplot('Position', [fMargin + xMargin + wLeft + 2*xMargin, fMargin + 5*yMargin + hQuarter*2, wRight, hQuarter], 'Tag', 'Raster2');
                h.Raster(3) = subplot('Position', [fMargin + xMargin + wLeft + 2*xMargin, fMargin + 3*yMargin + hQuarter*1, wRight, hQuarter], 'Tag', 'Raster3');
                h.Raster(4) = subplot('Position', [fMargin + xMargin + wLeft + 2*xMargin, fMargin + 1*yMargin + hQuarter*0, wRight, hQuarter], 'Tag', 'Raster4');
            end
			h.PETH 		= subplot('Position', [fMargin + xMargin, fMargin + yMargin, wLeft, hDown], 'Tag', 'PETH');

			if isempty(clusters)
				h.Figure.UserData.SelectedClusters = unique(obj.Spikes(iChannel).Cluster.Classes);
			else
				h.Figure.UserData.SelectedClusters = clusters;
			end

			hTitle = suptitle(displayName);

			%----------------------------------------------------
			%		Buttons: 1st row (clusters)
			%----------------------------------------------------
			hAxesTextCluster = axes('Position', [buttonWidth, 1 - buttonHeight - buttonYSpacing, buttonWidth, min(yMargin, buttonHeight)], 'Visible', 'off');
			hTextCluster = text(hAxesTextCluster, 0.5, 0.5, 'Clusters:', 'Tag', 'HideWhenSaving',...
				'HorizontalAlignment', 'center', 'FontSize', 10, 'FontWeight', 'bold');
			hPrev = hAxesTextCluster;

			hButtonSelClusters = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'Select ...',...
				'Callback', {@obj.GUIPlotClusters, iChannel, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonSelClusters;
			hPrev.Position(1) = hPrev.Position(1) + hPrev.Position(3) + buttonXSpacing;

			hButtonSelRef = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'Ref ...',...
				'Callback', {@obj.GUISelRef, iChannel, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonSelRef;
			hPrev.Position(1) = hPrev.Position(1) + hPrev.Position(3) + buttonXSpacing;

			hButtonPlotAllClusters = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'Expand ...',...
				'Callback', {@obj.GUIPlotAllClusters, iChannel, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonPlotAllClusters;
			hPrev.Position(1) = hPrev.Position(1) + hPrev.Position(3) + buttonXSpacing;

			hButtonMerge = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'Merge ...',...
				'Callback', {@obj.GUIMergeClusters, iChannel, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonMerge;
			hPrev.Position(1) = hPrev.Position(1) + hPrev.Position(3) + buttonXSpacing;

			hButtonRemove = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'Remove ...',...
				'Callback', {@obj.GUIRemoveClusters, iChannel, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonRemove;
			hPrev.Position(1) = hPrev.Position(1) + hPrev.Position(3) + buttonXSpacing;

			hButtonDecimate = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'Decimate ...',...
				'Callback', {@obj.GUIDecimateClusters, iChannel, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonDecimate;
			hPrev.Position(1) = hPrev.Position(1) + hPrev.Position(3) + buttonXSpacing;

			hButtonRecluster = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'Recluster ...',...
				'Callback', {@obj.GUIRecluster, iChannel, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonRecluster;
			hPrev.Position(1) = hPrev.Position(1) + hPrev.Position(3) + buttonXSpacing;

			%----------------------------------------------------
			%		Buttons: 2nd row (spikes)
			%----------------------------------------------------
			hPrev = hAxesTextCluster;
			hAxesTextCluster = axes('Position', hPrev.Position, 'Visible', 'off');
			hTextCluster = text(hAxesTextCluster, 0.5, 0.5, 'Spikes:', 'Tag', 'HideWhenSaving',...
				'HorizontalAlignment', 'center', 'FontSize', 10, 'FontWeight', 'bold');
			hAxesTextCluster.Position(2) = hAxesTextCluster.Position(2) - hAxesTextCluster.Position(4) - buttonYSpacing;
			hPrev = hAxesTextCluster;

			hButtonSelSpikes = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'Select ...',...
				'Callback', {@obj.GUISelectSpikes, iChannel, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonSelSpikes;
			hPrev.Position(1) = hPrev.Position(1) + hPrev.Position(3) + buttonXSpacing;

			hButtonExcludeSpikes = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'Exclude ...',...
				'Callback', {@obj.GUIExcludeSpikes, iChannel, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonExcludeSpikes;
			hPrev.Position(1) = hPrev.Position(1) + hPrev.Position(3) + buttonXSpacing;

			hButtonSelReset = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'Reset',...
				'Callback', {@obj.GUISelectAllSpikes, iChannel, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonSelReset;
			hPrev.Position(1) = hPrev.Position(1) + hPrev.Position(3) + buttonXSpacing;

			hButtonDeleteSpikes = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'Delete ...',...
				'Callback', {@obj.GUIDeleteSpikes, iChannel, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonDeleteSpikes;
			hPrev.Position(1) = hPrev.Position(1) + hPrev.Position(3) + buttonXSpacing;

			hButtonSpikesToCluster = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'To cluster ...',...
				'Callback', {@obj.GUISpikesToCluster, iChannel, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonSpikesToCluster;
			hPrev.Position(1) = hPrev.Position(1) + hPrev.Position(3) + buttonXSpacing;

			hButtonCullISI = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'Cull ISI ...',...
				'Callback', {@obj.GUISpikeCullLowISI, iChannel, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonCullISI;
			hPrev.Position(1) = hPrev.Position(1) + hPrev.Position(3) + buttonXSpacing;

			%----------------------------------------------------
			%		Buttons: vertical (plot options)
			%----------------------------------------------------
			hButtonPlotRefresh = uicontrol(...
				'Style', 'togglebutton',...
				'String', 'Refresh',...
				'Callback', {@obj.GUITogglePlotRefresh, iChannel, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Value', h.Figure.UserData.PlotRefreshEnabled,...
				'Position', [buttonXSpacing, h.Waveform.Position(2) + h.Waveform.Position(4) - buttonHeight, buttonWidth, buttonHeight]);
			hPrev = hButtonPlotRefresh;
            
			hButtonPlotISI = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'ISI',...
				'Callback', {@obj.GUIPlotISI, iChannel, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonPlotISI;
			hPrev.Position(2) = hPrev.Position(2) - hPrev.Position(4) - buttonYSpacing;

            
			hButtonPlotMean = uicontrol(...
				'Style', 'togglebutton',...
				'String', 'Mean',...
				'Callback', {@obj.GUIPlotMean, iChannel, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Value', h.Figure.UserData.PlotMean,...
				'Position', hPrev.Position);
			hPrev = hButtonPlotMean;
			hPrev.Position(2) = hPrev.Position(2) - hPrev.Position(4) - buttonYSpacing;

			hButtonYLim = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'YLim',...
				'Callback', {@(~, ~, ax) ylim(ax, 'auto'), h.Waveform},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonYLim;
			hPrev.Position(2) = hPrev.Position(2) - hPrev.Position(4) - buttonYSpacing;

			hButtonSavePlot = uicontrol(...
				'Style', 'pushbutton',...
				'String', 'Clipboard',...
				'Callback', {@obj.GUISavePlot, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hPrev = hButtonSavePlot;
			hPrev.Position(2) = hPrev.Position(2) - hPrev.Position(4) - buttonYSpacing;

			nextChn = find(allChannels == iChannel) + 1;
			nextChn = mod(nextChn, length(allChannels));
			if nextChn == 0
				nextChn = length(allChannels);
			end
			nextChn = allChannels(nextChn);

			prevChn = find(allChannels == iChannel) - 1;
			prevChn = mod(prevChn, length(allChannels));
			if prevChn == 0
				prevChn = length(allChannels);
			end
			prevChn = allChannels(prevChn);

			hButtonNextChn = uicontrol(h.Figure,...
				'Style', 'pushbutton',...
				'String', 'Next Chn',...
				'Callback', {@(~, ~) obj.PlotChannel(nextChn, ...
                'Reference', reference, 'Event', event, 'Exclude', exclude, ...
                'Reference2', reference2, 'Event2', event2, 'Exclude2', exclude2, ...
                'Reference3', reference3, 'Event3', event3, 'Exclude3', exclude3, ...
                'Reference4', reference4, 'Event4', event4, 'Exclude4', exclude4, ...
                'Clusters', clusters, 'ReferenceCluster', referenceCluster, 'WaveformWindow', waveformWindow, 'ExtendedWindow', extendedWindow, 'MinTrialLength', minTrialLength, 'Bins', bins, ...
                'BinMethod', binMethod, 'SpikeRateWindow', spikeRateWindow, 'RasterXLim', rasterXLim, 'WaveformYLim', waveformYLim, 'FontSize', fontSize, 'PrintMode', printMode, ...
                'FrameRate', frameRate, 'PlotStim', plotStim, 'PlotPETH', plotPETH, 'Fig', h.Figure, ...
                'PlotStimBlue', plotStimBlue, 'PlotStimOrange', plotStimOrange, 'TwoColorExperiment', isTCE)},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', [1 - xMargin - 2*buttonWidth, 1 - yMargin, buttonWidth, min(yMargin, buttonHeight)]);
			hPrev = hButtonNextChn;

			hAxesTextCurChn = axes('Position', hPrev.Position, 'Visible', 'off');
			hTextCurChn = text(hAxesTextCurChn, 0.5, 0.5,...
				sprintf('C%dF%d (%d/%d)', iChannelDisp, iChannel, find(allChannels==iChannel), length(allChannels)),...
				'Tag', 'HideWhenSaving', 'HorizontalAlignment', 'center', 'FontSize', 10, 'FontWeight', 'bold');
			hAxesTextCurChn.Position(1) = hAxesTextCurChn.Position(1) - hAxesTextCurChn.Position(3) - buttonXSpacing;
			hPrev = hAxesTextCurChn;

			hButtonDeleteChn = uicontrol(h.Figure,...
				'Style', 'pushbutton',...
				'String', 'Delete Chn',...
				'Callback', {@obj.GUIDeleteChannel, iChannel, nextChn, p, h},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hButtonDeleteChn.Position(2) = hButtonDeleteChn.Position(2) - hButtonDeleteChn.Position(4);

			hButtonPrevChn = uicontrol(h.Figure,...
				'Style', 'pushbutton',...
				'String', 'Prev Chn',...
				'Callback', {@(~, ~) obj.PlotChannel(prevChn, ...
                'Reference', reference, 'Event', event, 'Exclude', exclude, ...
                'Reference2', reference2, 'Event2', event2, 'Exclude2', exclude2, ...
                'Reference3', reference3, 'Event3', event3, 'Exclude3', exclude3, ...
                'Reference4', reference4, 'Event4', event4, 'Exclude4', exclude4, ...
                'Clusters', clusters, 'ReferenceCluster', referenceCluster, 'WaveformWindow', waveformWindow, 'ExtendedWindow', extendedWindow, 'MinTrialLength', minTrialLength, 'Bins', bins, ...
                'BinMethod', binMethod, 'SpikeRateWindow', spikeRateWindow, 'RasterXLim', rasterXLim, 'WaveformYLim', waveformYLim, 'FontSize', fontSize, 'PrintMode', printMode, ...
                'FrameRate', frameRate, 'PlotStim', plotStim, 'Fig', h.Figure, ...
                'PlotStimBlue', plotStimBlue, 'PlotStimOrange', plotStimOrange, 'TwoColorExperiment', isTCE)},...
				'BusyAction', 'cancel',...
				'Units', 'Normalized',...
				'Position', hPrev.Position);
			hButtonPrevChn.Position(1) = hButtonPrevChn.Position(1) - hButtonPrevChn.Position(3) - buttonXSpacing;
			hPrev = hButtonPrevChn;

			obj.GUIBusy(h.Figure, true);
			obj.ReplotChannel(iChannel, p, h);

            if h.Figure.UserData.PlotRefreshEnabled
                if nRasters <= 2
                    if (~isempty(event2) || plotStim)
                        numTrials = max(h.Raster(1).Children(1).YData);
                        numTrials2 = max(h.Raster(2).Children(1).YData);
                        hRasterUp = (1 - 2*fMargin - 5*yMargin)*numTrials/(numTrials + numTrials2);
                        hRasterDown = (1 - 2*fMargin - 5*yMargin)*numTrials2/(numTrials + numTrials2);
                        h.Raster(1).Position(2) = fMargin + 3*yMargin + hRasterDown;
                        h.Raster(2).Position(2) = fMargin + yMargin;
                        h.Raster(1).Position(4) = hRasterUp;
                        h.Raster(2).Position(4) = hRasterDown;
                    else
                        h.Raster(1).Position(2) = fMargin + yMargin;
                        h.Raster(1).Position(4) = (1 - 2*fMargin - 2*yMargin); 
                    end
                end
            end

			obj.GUIBusy(h.Figure, false);
			set(h.Figure, 'Visible', 'on');

            if nargout == 0
                varargout = {};
            else
			    varargout = {h};
            end
		end

		function PlotAllClusters(obj, channel, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addParameter(p, 'Clusters', [], @isnumeric);
			addParameter(p, 'ReferenceCluster', [], @isnumeric);
			addParameter(p, 'WaveformWindow', [], @isnumeric);
			addParameter(p, 'WaveformYLim', [-200, 200], @(x) isnumeric(x) || ischar(x));
			addParameter(p, 'FontSize', 8, @isnumeric);
			addParameter(p, 'FrameRate', 0, @isnumeric);
			addParameter(p, 'PlotMean', true, @islogical);
			addParameter(p, 'Fig', []);
			addParameter(p, 'FigMain', []);
			parse(p, channel, varargin{:});
			iChannel 			= p.Results.Channel;
			clusters 			= p.Results.Clusters;
			referenceCluster 	= p.Results.ReferenceCluster;
			waveformWindow 		= p.Results.WaveformWindow;
			waveformYLim		= p.Results.WaveformYLim;
			fontSize 			= p.Results.FontSize;
			frameRate 			= p.Results.FrameRate;
			plotMean 			= p.Results.PlotMean;
			hFigure 			= p.Results.Fig;
			hFigureMain 		= p.Results.FigMain;

			if isempty(clusters)
				clusters = unique(obj.Spikes(channel).Cluster.Classes);
			end
			numClusters = length(clusters);
			numCols = 4;

			xPadding = 0.03*numCols/numClusters;
			yPadding = 0.03;
			wAx = (1 - (numClusters + 1)*xPadding)/numClusters;
			hAx = (1 - 3*yPadding)/2;
			ySlider = 0.025;

			if ~isempty(hFigureMain) && isfield(hFigureMain.UserData, 'PlotMean')
				plotMean = hFigureMain.UserData.PlotMean;
			end

			if isempty(hFigure)
				hFigure	= figure('Units', 'Normalized', 'Position', [0, 0.1, 1, 0.7], 'GraphicsSmoothing', 'off');
				hPanel = uipanel('Parent', hFigure, 'Position', [0, ySlider, numClusters/numCols, 1 - ySlider]);
				if numClusters > numCols
					hSlider = uicontrol('Style', 'slider', 'Units', 'Normalized', 'Position', [0, 0, 1, ySlider],...
						'Min', 0, 'Max', numClusters/numCols - 1, 'SliderStep', (numClusters/numCols - 1)./[numClusters, numClusters/numCols],...
						'Callback', {@(hSlider, ~) set(hPanel, 'Position', [-hSlider.Value, ySlider, numClusters/numCols, 1 - ySlider])});
				end
				hWaveform = gobjects(1, numClusters);
				hFeature = gobjects(1, numClusters);
				for iAx = 1:numClusters
					hWaveform(iAx) = axes(hPanel, 'Units', 'Normalized', 'OuterPosition', [iAx*xPadding + (iAx - 1)*wAx, 2*yPadding + hAx, wAx, hAx]);
					hFeature(iAx) = axes(hPanel, 'Units', 'Normalized', 'OuterPosition', [iAx*xPadding + (iAx - 1)*wAx, yPadding, wAx, hAx]);
					obj.PlotWaveforms(channel, 'Clusters', clusters, 'SelectedCluster', iAx, 'ReferenceCluster', referenceCluster,...
						'WaveformWindow', waveformWindow, 'YLim', waveformYLim, 'FrameRate', frameRate, 'PlotMean', plotMean,...
						'Ax', [hFeature(iAx), hWaveform(iAx)]);
				end
			end
		end

		function ReplotChannel(obj, iChannel, p, h)
			reference 		= p.Results.Reference;
			event 			= p.Results.Event;
			exclude 		= p.Results.Exclude;
            reference2      = p.Results.Reference2;
			event2 			= p.Results.Event2;
            exclude2 		= p.Results.Exclude2;
            reference3      = p.Results.Reference3;
            event3 			= p.Results.Event3;
            exclude3 		= p.Results.Exclude3;
            reference4      = p.Results.Reference4;
            event4 			= p.Results.Event4;
            exclude4 		= p.Results.Exclude4;
			waveformWindow 	= p.Results.WaveformWindow;
			extendedWindow 	= p.Results.ExtendedWindow;
			minTrialLength 	= p.Results.MinTrialLength;
			bins 			= p.Results.Bins;
			binMethod 		= p.Results.BinMethod;
			spikeRateWindow = p.Results.SpikeRateWindow;
			rasterXLim 		= p.Results.RasterXLim;
			waveformYLim	= p.Results.WaveformYLim;
			frameRate 		= p.Results.FrameRate;
			plotStim 		= p.Results.PlotStim;
			plotStimBlue 	= p.Results.PlotStimBlue;
			plotStimOrange 	= p.Results.PlotStimOrange;
            plotPETH        = p.Results.PlotPETH;
            isTCE           = p.Results.TwoColorExperiment;
            justSpikes      = p.Results.JustSpikes;

            if isempty(reference2)
                reference2 = reference;
            end

            if ~h.Figure.UserData.PlotRefreshEnabled
                return
            end

            nRasters = 1;
            if ~isempty(event2) || plotStim || (plotStimBlue && plotStimOrange)
                nRasters = 2;
            end
            if ~isempty(event3)
                nRasters = nRasters + 1;
            end
            if ~isempty(event4)
                nRasters = nRasters + 1;
            end

			clusters = h.Figure.UserData.SelectedClusters;
			plotMean = h.Figure.UserData.PlotMean;
			referenceCluster = h.Figure.UserData.ReferenceCluster;
			selectedSampleIndex = h.Figure.UserData.SelectedSampleIndex;

			% Stop refresh if frameRate > 0
			if isfield(h.Waveform.UserData, 'hTimer')
				if isvalid(h.Waveform.UserData.hTimer)
					stop(h.Waveform.UserData.hTimer);
					delete(h.Waveform.UserData.hTimer);
				end
			end

			% Clear axes
			hNames = fieldnames(h);
			for iHandle = 1:length(hNames)
				if isgraphics(h.(hNames{iHandle}), 'Axes')
					cla(h.(hNames{iHandle}))
				end
			end

			% Replot newly selected clusters
            if ~justSpikes
                if isTCE
                    extWind = extendedWindow(1, :);
			        if isgraphics(h.Raster(1), 'Axes')
				        obj.RasterStim(iChannel, TwoColorExperiment=true, Clusters=clusters, ...
					        ExtendedWindow=extWind, SelectedSampleIndex=selectedSampleIndex, ...
					        Ax=h.Raster(1));
                    end
                elseif plotStimBlue && plotStimOrange
                    extWind = extendedWindow(1, :);
			        if isgraphics(h.Raster(1), 'Axes')
				        obj.RasterStim(iChannel, 'TrialEvent', 'StimBlueOn', 'StimOnEvent', 'StimBlueOn', 'StimOffEvent', 'StimBlueOff', ...
                            'Clusters', clusters,...
					        'ExtendedWindow', extWind, 'XLim', [-0.1, 0.5],...
					        'SelectedSampleIndex', selectedSampleIndex,...
					        'Ax', h.Raster(1));
                    end
                    if size(extendedWindow, 1) == 1
                        extWind = extendedWindow(1, :);
                    else
                        extWind = extendedWindow(2, :);
                    end
			        if isgraphics(h.Raster(2), 'Axes')
				        obj.RasterStim(iChannel, 'TrialEvent', 'StimOrangeOn', 'StimOnEvent', 'StimOrangeOn', 'StimOffEvent', 'StimOrangeOff', ...
                            'Clusters', clusters,...
					        'ExtendedWindow', extWind, 'XLim', [-0.1, 0.5],...
					        'SelectedSampleIndex', selectedSampleIndex,...
					        'Ax', h.Raster(2));
                    end
                else
			        if isgraphics(h.Raster(1), 'Axes')
                        xl = rasterXLim(1, :);
                        extWind = extendedWindow(1, :);
				        obj.Raster(iChannel, reference, event, exclude, 'Clusters', clusters,...
					        'AlignTo', 'Event', 'ExtendedWindow', extWind, 'XLim', xl,...
					        'SelectedSampleIndex', selectedSampleIndex, 'Sort', true,...
					        'Ax', h.Raster(1));
                        if plotPETH
				            obj.PETH(iChannel, reference, event, exclude, 'Clusters', clusters,...
					            'MinTrialLength', minTrialLength, 'Bins', bins, 'BinMethod', binMethod,...
					            'SpikeRateWindow', spikeRateWindow, 'ExtendedWindow', extWind,...
					            'SelectedSampleIndex', selectedSampleIndex,...
                                'XLim', xl, ...
					            'Ax', h.PETH);
                        end
			        end
        
                    if nRasters>=2 && isgraphics(h.Raster(2), 'Axes')
                        if size(extendedWindow, 1) == 1
                            extWind = extendedWindow(1, :);
                        else
                            extWind = extendedWindow(2, :);
                        end
                        if ~plotStim
                            if size(rasterXLim, 1) == 1
                                xl = rasterXLim(1, :);
                            else
                                xl = rasterXLim(2, :);
                            end
					        obj.Raster(iChannel, reference2, event2, exclude2, 'Clusters', clusters,...
						        'AlignTo', 'Event', 'ExtendedWindow', extWind, 'XLim', xl,...
						        'SelectedSampleIndex', selectedSampleIndex, 'Sort', true,...
						        'Ax', h.Raster(2));		
                	        if plotPETH
					            obj.PETH(iChannel, reference2, event2, exclude2, 'Clusters', clusters,...
						            'MinTrialLength', minTrialLength, 'Bins', bins, 'BinMethod', binMethod,...
						            'SpikeRateWindow', spikeRateWindow, 'ExtendedWindow', extWind,...
						            'SelectedSampleIndex', selectedSampleIndex,...
						            'LineStyle', '--',...
                                    'XLim', rasterXLim, ...
						            'Ax', h.PETH);
                            end
				        else
					        obj.RasterStim(iChannel, 'Clusters', clusters,...
						        'ExtendedWindow', extWind, 'XLim', [0, 2],...
						        'SelectedSampleIndex', selectedSampleIndex,...
						        'Ax', h.Raster(2));
				        end
                    end

                    if nRasters>=3 && isgraphics(h.Raster(3), 'Axes')
                        if size(rasterXLim, 1) == 1
                            xl = rasterXLim(1, :);
                        else
                            xl = rasterXLim(3, :);
                        end
                        if size(extendedWindow, 1) == 1
                            extWind = extendedWindow(1, :);
                        else
                            extWind = extendedWindow(3, :);
                        end
                        obj.Raster(iChannel, reference3, event3, exclude3, 'Clusters', clusters,...
                            'AlignTo', 'Reference', 'ExtendedWindow', extWind, 'XLim', xl,...
                            'SelectedSampleIndex', selectedSampleIndex, 'Sort', false,...
                            'Ax', h.Raster(3));
                    end

                    if nRasters>=4 && isgraphics(h.Raster(4), 'Axes')
                        if size(rasterXLim, 1) == 1
                            xl = rasterXLim(1, :);
                        else
                            xl = rasterXLim(4, :);
                        end
                        if size(extendedWindow, 1) == 1
                            extWind = extendedWindow(1, :);
                        else
                            extWind = extendedWindow(4, :);
                        end
                        obj.Raster(iChannel, reference4, event4, exclude4, 'Clusters', clusters,...
                            'AlignTo', 'Reference', 'ExtendedWindow', extWind, 'XLim', xl,...
                            'SelectedSampleIndex', selectedSampleIndex, 'Sort', false,...
                            'Ax', h.Raster(4));
                    end
                end
            end
    

			if isscalar(clusters)
				selectedCluster = clusters;
				clusters = [];
				if selectedCluster == referenceCluster
					referenceCluster = [];
				end
			else
				selectedCluster = [];
				referenceCluster = [];
			end

			obj.PlotWaveforms(iChannel, 'Clusters', clusters, 'WaveformWindow', waveformWindow,...
				'YLim', waveformYLim, 'FrameRate', frameRate, 'PlotMean', plotMean,...
				'ReferenceCluster', referenceCluster, 'SelectedCluster', selectedCluster,...
				'SelectedSampleIndex', selectedSampleIndex,...
				'Ax', [h.PCA, h.Waveform]);
		end

		function GUIBusy(obj, hFigure, busy)
			hButtons = findobj(hFigure.Children, 'Type', 'uicontrol');

			if busy
				set(hButtons, 'Enable', 'off')
			else
				set(hButtons, 'Enable', 'on')
			end
		end

		function GUIPlotClusters(obj, hButton, evnt, iChannel, p, h)
			obj.GUIBusy(h.Figure, true);
			liststr = cellfun(@num2str, num2cell(unique(obj.Spikes(iChannel).Cluster.Classes)), 'UniformOutput', false);

			[clusters, ok] = listdlg(...
				'PromptString', 'Plot clusters:',...
				'SelectionMode', 'multiple',...
				'OKString', 'Plot',...
				'ListString', liststr,...
				'InitialValue', [],...
				'ListSize', [250, 150]);

			if (ok && ~isempty(clusters))
				clusters = cellfun(@str2num, liststr(clusters));
				% Replot clusters
				h.Figure.UserData.SelectedClusters = clusters;
				obj.ReplotChannel(iChannel, p, h);
			end
			obj.GUIBusy(h.Figure, false);
		end

		function GUIRemoveClusters(obj, hButton, evnt, iChannel, p, h)
			obj.GUIBusy(h.Figure, true);
			liststr = cellfun(@num2str, num2cell(unique(obj.Spikes(iChannel).Cluster.Classes)), 'UniformOutput', false);

			[clusters, ok] = listdlg(...
				'PromptString', 'Remove clusters:',...
				'SelectionMode', 'multiple',...
				'OKString', 'Remove',...
				'ListString', liststr,...
				'InitialValue', [],...
				'ListSize', [250, 150]);

			if (ok && ~isempty(clusters))
				clusters = cellfun(@str2num, liststr(clusters));
				answer = questdlg(...
					['Permanently remove selected clusters (', mat2str(clusters), ')?'],...
					'Remove Cluster(s)',...
					'Remove', 'Cancel',...
					'Remove');
				if strcmpi(answer, 'Remove')
					% Remove selected clusters
					obj.ClusterRemove(iChannel, clusters);
					h.Figure.UserData.SelectedClusters = unique(obj.Spikes(iChannel).Cluster.Classes);
					h.Figure.UserData.SelectedSampleIndex = [];

					% Replot clusters
					obj.ReplotChannel(iChannel, p, h);
				end
			end
			obj.GUIBusy(h.Figure, false);
		end

		function GUIDecimateClusters(obj, hButton, evnt, iChannel, p, h)
			obj.GUIBusy(h.Figure, true);
			liststr = cellfun(@num2str, num2cell(unique(obj.Spikes(iChannel).Cluster.Classes)), 'UniformOutput', false);

			[clusters, ok] = listdlg(...
				'PromptString', 'Decimate clusters:',...
				'SelectionMode', 'multiple',...
				'OKString', 'Decimate',...
				'ListString', liststr,...
				'InitialValue', [],...
				'ListSize', [250, 150]);

			if (ok && ~isempty(clusters))
				clusters = cellfun(@str2num, liststr(clusters));
				answer = questdlg(...
					['Permanently decimate selected clusters (', mat2str(clusters), ')?'],...
					'Decimate Cluster(s)',...
					'Decimate', 'Cancel',...
					'Cancel');
				if strcmpi(answer, 'Decimate')
					% Decimate selected clusters
					for iCluster = clusters
						obj.ClusterDecimate(iChannel, iCluster);
					end

					h.Figure.UserData.SelectedSampleIndex = [];

					% Replot clusters
					obj.ReplotChannel(iChannel, p, h);
				end
			end
			obj.GUIBusy(h.Figure, false);
		end

		function GUIMergeClusters(obj, hButton, evnt, iChannel, p, h)
			obj.GUIBusy(h.Figure, true);
			liststr = cellfun(@num2str, num2cell(unique(obj.Spikes(iChannel).Cluster.Classes)), 'UniformOutput', false);

			[clusters, ok] = listdlg(...
				'PromptString', 'Merge clusters:',...
				'SelectionMode', 'multiple',...
				'OKString', 'Merge',...
				'ListString', liststr,...
				'InitialValue', [],...
				'ListSize', [250, 150]);

			if (ok && ~isempty(clusters))
				clusters = cellfun(@str2num, liststr(clusters));
				answer = questdlg(...
					['Merge selected clusters (', mat2str(clusters), ')?'],...
					'Merge Clusters',...
					'Merge', 'Cancel',...
					'Merge');
				if strcmpi(answer, 'Merge')
					% Merge selected clusters
					allClusters = unique(obj.Spikes(iChannel).Cluster.Classes);
					mergeList = [num2cell(allClusters(~ismember(allClusters, clusters))), {clusters}];
					obj.ClusterMerge(iChannel, mergeList);
					h.Figure.UserData.SelectedClusters = unique(obj.Spikes(iChannel).Cluster.Classes);

					% Replot clusters
					obj.ReplotChannel(iChannel, p, h);
				end
			end
			obj.GUIBusy(h.Figure, false);
		end

		function GUIRecluster(obj, hButton, evnt, iChannel, p, h)
			obj.GUIBusy(h.Figure, true);
			liststr = cellfun(@num2str, num2cell(unique(obj.Spikes(iChannel).Cluster.Classes)), 'UniformOutput', false);

			[clusters, ok] = listdlg(...
				'PromptString', 'Recluster clusters:',...
				'SelectionMode', 'multiple',...
				'OKString', 'Recluster',...
				'ListString', liststr,...
				'InitialValue', [],...
				'ListSize', [250, 150]);

			if (ok && ~isempty(clusters))
				clusters = cellfun(@str2num, liststr(clusters));
				answer = questdlg(...
					['Recluster selected clusters (', mat2str(clusters), ')?'],...
					'Recluster Clusters',...
					'Recluster', 'Refeature & recluster', 'Cancel',...
					'Recluster');

				if strcmp(answer, 'Cancel')
					obj.GUIBusy(h.Figure, false);
					return					
				end

				% Re-extract features
				if strcmp(answer, 'Refeature & recluster')
					params = obj.Spikes(iChannel).Feature.Parameters;
					answerFeatureMethod = questdlg(...
						'Select feature extraction method',...
						'Refeature',...
						'PCA', 'WaveletTransform', 'Cancel',...
						'Cancel');

					if strcmp(answerFeatureMethod, 'Cancel')
						obj.GUIBusy(h.Figure, false);
						return					
					end
				end

				% Recluster
				if ismember(answer, {'Recluster', 'Refeature & recluster'})
					% Recluster selected clusters
					clusterMethod = obj.Spikes(iChannel).Cluster.Method;
					% obj.Cluster(iChannel, 'Clusters', clusters, 'Method', clusterMethod);
					answerClusterMethod = inputdlg({'Number of clusters:', 'Cluster method:'}, 'Recluster', 1, {'2', clusterMethod});
					if ismember(lower(answerClusterMethod{2}), {'kmeans', 'spc', 'gaussian'})
						clusterMethod = lower(answerClusterMethod{2});
					else
						warning(['Unrecognized clustering method. Using ''', clusterMethod, ''' instead.']);
					end
					try
						numClusters = str2double(answerClusterMethod{1});
					catch
						numClusters = [];
					end
				end

				if strcmp(answer, 'Refeature & recluster')
					obj.FeatureExtract(iChannel, 'Method', answerFeatureMethod, 'Dimension', params.Dimension, 'WaveformWindow', params.WaveformWindow);
				end
				if ismember(answer, {'Recluster', 'Refeature & recluster'})
					obj.Cluster(iChannel, 'Clusters', clusters, 'Method', clusterMethod, 'NumClusters', numClusters);
					h.Figure.UserData.SelectedClusters = unique(obj.Spikes(iChannel).Cluster.Classes);
				end
				% Replot clusters
				obj.ReplotChannel(iChannel, p, h);
			end
			obj.GUIBusy(h.Figure, false);
        end

        function GUISpikeCullLowISI(obj, hButton, evnt, iChannel, p, h)
			obj.GUIBusy(h.Figure, true);
			liststr = cellfun(@num2str, num2cell(unique(obj.Spikes(iChannel).Cluster.Classes)), 'UniformOutput', false);

			[clusters, ok] = listdlg(...
				'PromptString', 'Cull low ISI for (combined) clusters:',...
				'SelectionMode', 'multiple',...
				'OKString', 'Cull ISI',...
				'ListString', liststr,...
				'InitialValue', [],...
				'ListSize', [250, 150]);

			if (ok && ~isempty(clusters))
				clusters = cellfun(@str2num, liststr(clusters));
                obj.SpikeCullLowISI(iChannel, 'Clusters', clusters, 'MinISI', 0.001);
            end
			obj.ReplotChannel(iChannel, p, h);
			obj.GUIBusy(h.Figure, false);
        end
        
		function GUISelRef(obj, hButton, evnt, iChannel, p, h)
			obj.GUIBusy(h.Figure, true);
			liststr = cellfun(@num2str, num2cell(unique(obj.Spikes(iChannel).Cluster.Classes)), 'UniformOutput', false);

			[referenceCluster, ok] = listdlg(...
				'PromptString', 'Select cluster as reference:',...
				'SelectionMode', 'single',...
				'OKString', 'Reference',...
				'CancelString', 'No Reference',...
				'ListString', liststr,...
				'InitialValue', [],...
				'ListSize', [250, 150]);

			if ok
				h.Figure.UserData.ReferenceCluster = cellfun(@str2num, liststr(referenceCluster));
			else
				h.Figure.UserData.ReferenceCluster = [];
			end
			obj.ReplotChannel(iChannel, p, h);

			obj.GUIBusy(h.Figure, false);
        end

        function GUITogglePlotRefresh(obj, hButton, evnt, iChannel, p, h)
            if h.Figure.UserData.PlotRefreshEnabled
                h.Figure.UserData.PlotRefreshEnabled = false;
            else
                obj.GUIBusy(h.Figure, true);
                h.Figure.UserData.PlotRefreshEnabled = true;
				obj.ReplotChannel(iChannel, p, h);
                obj.GUIBusy(h.Figure, false);
            end
        end
        
        function GUIPlotISI(obj, hButton, evnt, iChannel, h)
            obj.PlotISI(iChannel, h.Figure.UserData.SelectedClusters);
        end
        
		function GUIPlotMean(obj, hButton, evnt, iChannel, p, h)
			obj.GUIBusy(h.Figure, true);
			if logical(hButton.Value) ~= h.Figure.UserData.PlotMean
				h.Figure.UserData.PlotMean = logical(hButton.Value);
				obj.ReplotChannel(iChannel, p, h);
			end
			obj.GUIBusy(h.Figure, false);
		end

		function GUIPlotAllClusters(obj, hButton, evnt, iChannel, h)
			obj.GUIBusy(h.Figure, true);
			liststr = cellfun(@num2str, num2cell(unique(obj.Spikes(iChannel).Cluster.Classes)), 'UniformOutput', false);

			[referenceCluster, ok] = listdlg(...
				'PromptString', 'Select cluster as reference:',...
				'SelectionMode', 'single',...
				'OKString', 'Reference',...
				'ListString', liststr,...
				'InitialValue', [],...
				'ListSize', [250, 150]);

			if ok
				referenceCluster = cellfun(@str2num, liststr(referenceCluster));
				% Expand and plot all clusters
				obj.PlotAllClusters(iChannel, 'Clusters', h.Figure.UserData.SelectedClusters, 'ReferenceCluster', referenceCluster, 'FigMain', h.Figure);
			end
			obj.GUIBusy(h.Figure, false);
		end

		function GUISavePlot(obj, hButton, evnt, h, varargin)
			p = inputParser;
			addParameter(p, 'Filename', '', @ischar); % '' to copy to clipboard
			addParameter(p, 'Reformat', 'Raw', @ischar); % 'Raw', 'PETH', 'Raster', 'RasterAndPETH', 'RasterAndPETHAndWaveform'
			addParameter(p, 'CopyLegend', true, @islogical);
			addParameter(p, 'CopyLabel', true, @islogical);
			parse(p, varargin{:});
			filename 	= p.Results.Filename;
			reformat 	= p.Results.Reformat;
			copyLegend 	= p.Results.CopyLegend;
			copyLabel 	= p.Results.CopyLabel;

			hButtons 	= findobj(h.Figure.Children, 'Type', 'uicontrol');
			hTexts 		= findobj(h.Figure.Children, 'Type', 'Text', 'Tag', 'HideWhenSaving');

			hWaveform 	= findobj(h.Figure, 'Tag', 'Waveform');
			hPCA 		= findobj(h.Figure, 'Tag', 'PCA');
			hRaster 	= findobj(h.Figure, 'Tag', 'Raster');
			hRaster2 	= findobj(h.Figure, 'Tag', 'Raster2');
			hPETH 		= findobj(h.Figure, 'Tag', 'PETH');

			propertiesToCopy = {'Name', 'GraphicsSmoothing', 'DefaultAxesFontSize'};

			set(hButtons, 'Visible', 'off');
			set(hTexts, 'Visible', 'off');

			switch lower(reformat)
				case lower('Raw')
					hFigurePrint = h.Figure;
				case lower('PETH')
					hFigureNew = figure('Position', [0, 0, 1776/4, 999/3]);
					for iProp = 1:length(propertiesToCopy)
						set(hFigureNew, propertiesToCopy{iProp}, get(h.Figure, propertiesToCopy{iProp}));
					end
					hPETHNew = copyobj(hPETH, hFigureNew);
					title(hPETHNew, h.Figure.Name, 'Interpreter', 'none');
					hPETHNew.OuterPosition = [0, 0, 1, 1];

					set(hPETHNew, 'XLim', get(hRaster, 'XLim'));

					if copyLegend
						legend(hPETHNew, 'Location', 'northwest');
					end

					if ~copyLabel
						xlabel(hPETHNew, '');
						ylabel(hPETHNew, '');
					end

					hFigurePrint = hFigureNew;
				case lower('Raster')
					hFigureNew = figure();
					for iProp = 1:length(propertiesToCopy)
						set(hFigureNew, propertiesToCopy{iProp}, get(h.Figure, propertiesToCopy{iProp}));
					end
					hRasterNew = copyobj(hRaster, hFigureNew);
					title(hRasterNew, h.Figure.Name, 'Interpreter', 'none');
					hRasterNew.OuterPosition = [0, 0, 1, 1];

					set(hRasterNew, 'XLim', get(hRaster, 'XLim'));

					if copyLegend
						legend(hRaster, 'Location', 'northwest');
					end

					if ~copyLabel
						xlabel(hRaster, '');
						ylabel(hRaster, '');
					end

					hFigurePrint = hFigureNew;
				case lower('RasterAndPETH')
					hFigureNew = figure('Position', [2 42 958 954]);
					for iProp = 1:length(propertiesToCopy)
						set(hFigureNew, propertiesToCopy{iProp}, get(h.Figure, propertiesToCopy{iProp}));
					end
					hRasterNew = copyobj(hRaster, hFigureNew);
					hRasterNew.OuterPosition = [0, 0.5, 1, 0.5];

					hPETHNew = copyobj(hPETH, hFigureNew);
					hPETHNew.OuterPosition = [0, 0, 1, 0.5];
					ylabel(hPETHNew, 'Spikes/s')

					set(hPETHNew, 'XLim', get(hRasterNew, 'XLim'));

					if copyLegend
						legend(hRaster, 'Location', 'northwest');
						legend(hPETHNew, 'Location', 'northwest');
					end

					% hTitle = suptitle(h.Figure.Name);
					hFigurePrint = hFigureNew;
				case lower('RasterAndPETHAndWaveform')
					hFigureNew = figure('Position', [2 42 958 954]);
					for iProp = 1:length(propertiesToCopy)
						set(hFigureNew, propertiesToCopy{iProp}, get(h.Figure, propertiesToCopy{iProp}));
					end
					hRasterNew = copyobj(hRaster, hFigureNew);
					hRasterNew.OuterPosition = [0, 0.5, 1, 0.5];

					hPETHNew = copyobj(hPETH, hFigureNew);
					hPETHNew.OuterPosition = [0, 0, 1, 0.5];
					ylabel(hPETHNew, 'Spikes/s')

					hWaveformNew = copyobj(hWaveform, hFigureNew);
					hWaveformNew.Position(1) = hRasterNew.Position(1) + 1/16*hRasterNew.Position(3);
					hWaveformNew.Position(3) = 0.25*hRasterNew.Position(3);
					hWaveformNew.Position(4) = 0.4*hRasterNew.Position(4);
					hWaveformNew.Position(2) = hRasterNew.Position(2) + hRasterNew.Position(4) - hWaveformNew.Position(3);
					hWaveformNew.Visible = 'off';

					set(hPETHNew, 'XLim', get(hRasterNew, 'XLim'));

					if copyLegend
						legend(hRasterNew, 'Location', 'north', 'Interpreter', 'none');
						legend(hPETHNew, 'Location', 'best', 'Interpreter', 'none');
					end

					% hTitle = suptitle(h.Figure.Name);
					hFigurePrint = hFigureNew;
				case lower('DualRasterAndWaveform')
					hFigureNew = figure('Position', [2 42 958 954]);
					for iProp = 1:length(propertiesToCopy)
						set(hFigureNew, propertiesToCopy{iProp}, get(h.Figure, propertiesToCopy{iProp}));
					end
					hRasterNew = copyobj(hRaster, hFigureNew);
					hRasterNew.OuterPosition = [0, hRaster2.Position(4)/(hRaster.Position(4) + hRaster2.Position(4)), 1, hRaster.Position(4)/(hRaster.Position(4) + hRaster2.Position(4))];
					xlabel(hRasterNew, '');
					title(hRasterNew, 'Lever Press')

					hRaster2New = copyobj(hRaster2, hFigureNew);
					hRaster2New.OuterPosition = [0, 0, 1, hRaster2.Position(4)/(hRaster.Position(4) + hRaster2.Position(4))];
					xlabel(hRaster2New, 'Time to movement (s)');
					title(hRaster2New, 'Lick')

					hWaveformNew = copyobj(hWaveform, hFigureNew);
					hWaveformNew.Position(1) = hRasterNew.Position(1) + 1/16*hRasterNew.Position(3);
					hWaveformNew.Position(3) = 0.25*hRasterNew.Position(3);
					hWaveformNew.Position(4) = 0.4*hRasterNew.Position(4);
					hWaveformNew.Position(2) = hRasterNew.Position(2) + hRasterNew.Position(4) - hWaveformNew.Position(3);
					hWaveformNew.Visible = 'off';

					if copyLegend
						legend(hRasterNew, 'Location', 'north');
						legend(hRaster2New, 'Location', 'north');
					end

					% hTitle = suptitle(h.Figure.Name);
					hFigurePrint = hFigureNew;

				case lower('RasterAndStimAndWaveform')
					hFigureNew = figure('Position', [2 42 958 954]);
					for iProp = 1:length(propertiesToCopy)
						set(hFigureNew, propertiesToCopy{iProp}, get(h.Figure, propertiesToCopy{iProp}));
					end
					hRasterNew = copyobj(hRaster, hFigureNew);
					hRasterNew.OuterPosition = [0, hRaster2.Position(4)/(hRaster.Position(4) + hRaster2.Position(4)), 1, hRaster.Position(4)/(hRaster.Position(4) + hRaster2.Position(4))];
					xlabel(hRasterNew, '');
					title(hRasterNew, 'Lever Press')

					hRaster2New = copyobj(hRaster2, hFigureNew);
					hRaster2New.OuterPosition = [0, 0, 1, hRaster2.Position(4)/(hRaster.Position(4) + hRaster2.Position(4))];
					xlabel(hRaster2New, 'Time to first stimOn (s)');
					title(hRaster2New, 'Stim')

					hWaveformNew = copyobj(hWaveform, hFigureNew);
					hWaveformNew.Position(1) = hRasterNew.Position(1) + 1/16*hRasterNew.Position(3);
					hWaveformNew.Position(3) = 0.25*hRasterNew.Position(3);
					hWaveformNew.Position(4) = 0.4*hRasterNew.Position(4);
					hWaveformNew.Position(2) = hRasterNew.Position(2) + hRasterNew.Position(4) - hWaveformNew.Position(3);
					hWaveformNew.Visible = 'off';

					if copyLegend
						legend(hRasterNew, 'Location', 'north');
						legend(hRaster2New, 'Location', 'north');
					end

					% hTitle = suptitle(h.Figure.Name);
					hFigurePrint = hFigureNew;

				case lower('PETHAndStim')
					hFigureNew = figure('Position', [2 42 958 954]);
					for iProp = 1:length(propertiesToCopy)
						set(hFigureNew, propertiesToCopy{iProp}, get(h.Figure, propertiesToCopy{iProp}));
					end
					hRasterNew = copyobj(hRaster2, hFigureNew);
					hRasterNew.OuterPosition = [0, 0.5, 1, 0.5];

					hPETHNew = copyobj(hPETH, hFigureNew);
					hPETHNew.OuterPosition = [0, 0, 1, 0.5];
					ylabel(hPETHNew, 'Spikes/s')

					hWaveformNew = copyobj(hWaveform, hFigureNew);
					hWaveformNew.Position(1) = hRasterNew.Position(1) + 1/16*hRasterNew.Position(3);
					hWaveformNew.Position(3) = 0.25*hRasterNew.Position(3);
					hWaveformNew.Position(4) = 0.4*hRasterNew.Position(4);
					hWaveformNew.Position(2) = hRasterNew.Position(2) + hRasterNew.Position(4) - hWaveformNew.Position(3);
					hWaveformNew.Visible = 'off';

					set(hPETHNew, 'XLim', get(hRasterNew, 'XLim'));

					if copyLegend
						legend(hRasterNew, 'Location', 'north');
						legend(hPETHNew, 'Location', 'best');
					end

					hTitle = suptitle(h.Figure.Name);
					hFigurePrint = hFigureNew;
			end

			if isempty(filename)
				print(hFigurePrint, '-clipboard', '-dbitmap')
			else
				print(hFigurePrint, filename, '-dpng')
				savefig(hFigurePrint, filename)
            end
            try
    			set(hButtons, 'Visible', 'on');
        		set(hTexts, 'Visible', 'on');		
            end
			close(hFigurePrint)			
		end

		function GUIDeleteChannel(obj, hButton, evnt, iChannel, nextChn, p, h)
			obj.GUIBusy(h.Figure, true);
			answer = questdlg(...
				['Permanently delete current channel (', num2str(iChannel), ')?'],...
				'Delete channel',...
				'Delete', 'Cancel',...
				'Cancel');
			if strcmpi(answer, 'Delete')
				% Delete channel
				for field = fieldnames(obj.Spikes)'
					obj.Spikes(iChannel).(field{1}) = [];
				end				
				if nextChn == iChannel
					close(h.Figure)
				else
					reference 			= p.Results.Reference;
					event 				= p.Results.Event;
					exclude 			= p.Results.Exclude;
					event2 				= p.Results.Event2;
					exclude2 			= p.Results.Exclude2;
					clusters 			= p.Results.Clusters;
					referenceCluster	= p.Results.ReferenceCluster;
					waveformWindow 		= p.Results.WaveformWindow;
					extendedWindow 		= p.Results.ExtendedWindow;
					minTrialLength 		= p.Results.MinTrialLength;
					bins 				= p.Results.Bins;
					binMethod 			= p.Results.BinMethod;
					spikeRateWindow 	= p.Results.SpikeRateWindow;
					rasterXLim 			= p.Results.RasterXLim;
					waveformYLim		= p.Results.WaveformYLim;
					fontSize 			= p.Results.FontSize;
					printMode 			= p.Results.PrintMode;
					frameRate 			= p.Results.FrameRate;
					plotStim 			= p.Results.PlotStim;
                    isTCE               = p.Results.TwoColorExperiment;

					obj.PlotChannel(nextChn, 'Reference', reference, 'Event', event, 'Exclude', exclude, 'Event2', event2, 'Exclude2', exclude2, 'Clusters', clusters, 'ReferenceCluster', referenceCluster, 'WaveformWindow', waveformWindow, 'ExtendedWindow', extendedWindow, 'MinTrialLength', minTrialLength, 'Bins', bins, 'BinMethod', binMethod, 'SpikeRateWindow', spikeRateWindow, 'RasterXLim', rasterXLim, 'WaveformYLim', waveformYLim, 'FontSize', fontSize, 'PrintMode', printMode, 'FrameRate', frameRate, 'Fig', h.Figure, 'PlotStim', plotStim, 'TwoColorExperiment', isTCE);
				end
			end
			obj.GUIBusy(h.Figure, false);
		end

		function GUISelectSpikes(obj, hButton, evnt, iChannel, p, h)
			obj.GUIBusy(h.Figure, true);

			% Add onButtonDown EH for all axes
			set(h.Waveform, 'ButtonDownFcn', {@obj.GUISelectSpikesOnAxesSelected, iChannel, p, h, 'Waveform', false});
			set(h.PCA, 'ButtonDownFcn', {@obj.GUISelectSpikesOnAxesSelected, iChannel, p, h, 'Feature', false});
			set(h.Raster(1), 'ButtonDownFcn', {@obj.GUISelectSpikesOnAxesSelected, iChannel, p, h, 'Raster', false});
			set(h.Raster(2), 'ButtonDownFcn', {@obj.GUISelectSpikesOnAxesSelected, iChannel, p, h, 'Raster', false});
			set([h.Waveform, h.PCA, h.Raster(1), h.Raster(2)], 'Box', 'on', 'LineWidth', 2, 'XColor', 'r', 'YColor', 'r');
		end

		function GUIExcludeSpikes(obj, hButton, evnt, iChannel, p, h)
			obj.GUIBusy(h.Figure, true);

			% Add onButtonDown EH for all axes
			set(h.Waveform, 'ButtonDownFcn', {@obj.GUISelectSpikesOnAxesSelected, iChannel, p, h, 'Waveform', true});
			set(h.PCA, 'ButtonDownFcn', {@obj.GUISelectSpikesOnAxesSelected, iChannel, p, h, 'Feature', true});
			set(h.Raster(1), 'ButtonDownFcn', {@obj.GUISelectSpikesOnAxesSelected, iChannel, p, h, 'Raster', true});
			set(h.Raster(2), 'ButtonDownFcn', {@obj.GUISelectSpikesOnAxesSelected, iChannel, p, h, 'Raster', true});
			set([h.Waveform, h.PCA, h.Raster(1), h.Raster(2)], 'Box', 'on', 'LineWidth', 2, 'XColor', 'r', 'YColor', 'r');
		end

		function GUISelectAllSpikes(obj, hButton, evnt, iChannel, p, h)
			obj.GUIBusy(h.Figure, true);
			h.Figure.UserData.SelectedSampleIndex = [];
			obj.ReplotChannel(iChannel, p, h);
			obj.GUIBusy(h.Figure, false);
		end

		function GUISelectSpikesOnAxesSelected(obj, hAxes, evnt, iChannel, p, h, selectionMode, exclude)
			% Remove onButtonDown EH for all axes
			set([h.Waveform, h.PCA, h.Raster(1), h.Raster(2)], 'ButtonDownFcn', '');

			switch lower(selectionMode)
				case 'waveform'
					set([h.PCA, h.Raster(1)], 'Box', 'off', 'LineWidth', 0.5, 'XColor', 'k', 'YColor', 'k');
					switch evnt.Button
						case 1 % LMB - hoop mode
							[x, y] = getline(hAxes);
							hoop = [x, y];
							if size(hoop, 1) == 2
								selection = obj.GetSpikesByHoop(iChannel, hoop, 'Clusters', h.Figure.UserData.SelectedClusters, 'SampleIndex', h.Figure.UserData.SelectedSampleIndex);
							else
								selection = [];
							end
						case 3 % RMB - threshold mode
							axes(hAxes);
							[~, threshold] = ginput(1);
							if ~isempty(threshold)
								selection = obj.GetSpikesByThreshold(iChannel, threshold, 'Clusters', h.Figure.UserData.SelectedClusters, 'SampleIndex', h.Figure.UserData.SelectedSampleIndex);
							else
								selection = [];
							end
					end
				case 'feature'
					set([h.Waveform, h.Raster(1)], 'Box', 'off', 'LineWidth', 0.5, 'XColor', 'k', 'YColor', 'k');
					[x, y] = getline(hAxes, 'closed');
					polygon = [x, y];
					if size(polygon, 1) >= 3
						selection = obj.GetSpikesByFeature(iChannel, polygon, 'Clusters', h.Figure.UserData.SelectedClusters, 'SampleIndex', h.Figure.UserData.SelectedSampleIndex);
					else
						selection = [];
					end
				case 'raster'
					set([h.Waveform, h.PCA], 'Box', 'off', 'LineWidth', 0.5, 'XColor', 'k', 'YColor', 'k');
					rect = getrect(hAxes);
					if nnz(rect(3:4)) == 2
						pp = hAxes.UserData.PlotParams;
						switch lower(pp.AlignTo)
							case 'reference'
								windowReference = 'Start';
							case 'event'
								windowReference = 'End';
						end
						selection = obj.GetSpikesByTrial(iChannel, 'Reference', pp.Reference, 'Event', pp.Event, 'Exclude', pp.Exclude,...
							'Clusters', h.Figure.UserData.SelectedClusters, 'SampleIndex', h.Figure.UserData.SelectedSampleIndex, 'Window', [rect(1), rect(1) + rect(3)], 'WindowReference', windowReference);
					else
						selection = [];
					end
				otherwise
					set([h.Waveform, h.PCA, h.Raster(1), h.Raster(2)], 'Box', 'off', 'LineWidth', 0.5, 'XColor', 'k', 'YColor', 'k');
					obj.GUIBusy(h.Figure, false);
					return
			end

			if isempty(h.Figure.UserData.SelectedSampleIndex)
				originalSelection = obj.Spikes(iChannel).SampleIndex;
			else
				originalSelection = h.Figure.UserData.SelectedSampleIndex;
			end

			if ~isempty(selection)
				if exclude
					h.Figure.UserData.SelectedSampleIndex = setdiff(originalSelection, selection);
				else
					h.Figure.UserData.SelectedSampleIndex = intersect(originalSelection, selection);
				end
			end

			set([h.Waveform, h.PCA, h.Raster(1), h.Raster(2)], 'Box', 'off', 'LineWidth', 0.5, 'XColor', 'k', 'YColor', 'k');

			obj.ReplotChannel(iChannel, p, h);

			obj.GUIBusy(h.Figure, false);
		end

		function GUIDeleteSpikes(obj, hButton, evnt, iChannel, p, h)
			obj.GUIBusy(h.Figure, true);

			selectedClusters 	= h.Figure.UserData.SelectedClusters;
			selectedSampleIndex = h.Figure.UserData.SelectedSampleIndex;
			classes 			= obj.Spikes(iChannel).Cluster.Classes;
			sampleIndex 		= obj.Spikes(iChannel).SampleIndex;

			if isempty(selectedClusters)
				numSeletecdClusters = length(unique(classes));
				if isempty(selectedSampleIndex)
					numSelectedSpikes = length(obj.Spikes(iChannel).SampleIndex);
				else
					numSelectedSpikes = length(selectedSampleIndex);
				end
			else
				numSeletecdClusters = length(selectedClusters);
				if isempty(selectedSampleIndex)
					numSelectedSpikes = nnz(ismember(classes, selectedClusters));
				else
					sampleIndex = sampleIndex(ismember(classes, selectedClusters));
					numSelectedSpikes = nnz(ismember(sampleIndex, selectedSampleIndex));
				end
			end

			answer = questdlg(...
				['Permanently delete ' , num2str(numSelectedSpikes), ' spikes from ', num2str(numSeletecdClusters), ' clusters?'],...
				'Delete spikes',...
				'Delete', 'Cancel',...
				'Cancel');
			if strcmpi(answer, 'Delete')
				obj.DeleteWaveforms(iChannel, selectedSampleIndex, 'IndexType', 'SampleIndex', 'Clusters', selectedClusters);
				h.Figure.UserData.SelectedSampleIndex = [];
				h.Figure.UserData.SelectedCluster = [];
				obj.ReplotChannel(iChannel, p, h);
			end

			obj.GUIBusy(h.Figure, false);
		end

		function GUISpikesToCluster(obj, hButton, evnt, iChannel, p, h)
			obj.GUIBusy(h.Figure, true);
			liststr = {'New'};
			liststr = [liststr, cellfun(@num2str, num2cell(unique(obj.Spikes(iChannel).Cluster.Classes)), 'UniformOutput', false)];

			selectedClusters 	= h.Figure.UserData.SelectedClusters;
			selectedSampleIndex = h.Figure.UserData.SelectedSampleIndex;
			classes 			= obj.Spikes(iChannel).Cluster.Classes;
			sampleIndex 		= obj.Spikes(iChannel).SampleIndex;

			if isempty(selectedClusters)
				numSeletecdClusters = length(unique(classes));
				if isempty(selectedSampleIndex)
					selected = 1:length(obj.Spikes(iChannel).SampleIndex);
				else
					selected = find(ismember(sampleIndex, selectedSampleIndex));
				end
			else
				numSeletecdClusters = length(selectedClusters);
				if isempty(selectedSampleIndex)
					selected = find(ismember(classes, selectedClusters));
				else
					sampleIndexInCluster = sampleIndex(ismember(classes, selectedClusters));
					sampleIndexInBoth = intersect(sampleIndexInCluster, selectedSampleIndex);
					selected = find(ismember(sampleIndex, sampleIndexInBoth));
				end
			end

			numSelectedSpikes = length(selected);
			[selection, ok] = listdlg(...
				'PromptString', ['Move ' , num2str(numSelectedSpikes), ' spikes from ', num2str(numSeletecdClusters), ' clusters to selected cluster:'],...
				'SelectionMode', 'single',...
				'OKString', 'Move',...
				'ListString', liststr,...
				'InitialValue', [],...
				'ListSize', [250, 150]);

			if ok
				if strcmpi(liststr{selection}, 'New')
					newClass = 1 + max(obj.Spikes(iChannel).Cluster.Classes);
				else
					newClass = str2num(liststr{selection});
				end
				obj.Spikes(iChannel).Cluster.Classes(selected) = newClass;

				% Remove empty clusters and consolidate cluster number
				if length(unique(obj.Spikes(iChannel).Cluster.Classes)) < max(obj.Spikes(iChannel).Cluster.Classes)
					obj.ClusterMerge(iChannel, num2cell(unique(obj.Spikes(iChannel).Cluster.Classes)));
					h.Figure.UserData.SelectedClusters = [];
				else
					h.Figure.UserData.SelectedClusters = unique([h.Figure.UserData.SelectedClusters, newClass]);
				end
				h.Figure.UserData.SelectedSampleIndex = [];

				obj.ReplotChannel(iChannel, p, h);
			end
			obj.GUIBusy(h.Figure, false);
		end

		% Sort spikes and digital events into trial structure
		function varargout = GetSpikesByTrial(obj, channel, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addParameter(p, 'Reference', 'CueOn', @(x) isnumeric(x) || ischar(x)); % Timestamps for trial start events, or event name, 'CueOn'
			addParameter(p, 'Event', 'PressOn', @(x) isnumeric(x) || ischar(x)); % Timestamps for trial end events, or event name, 'PressOn'
			addParameter(p, 'Exclude', 'Lick', @ischar); % Event name, 'LickOn'
			addParameter(p, 'Clusters', [], @isnumeric);
			addParameter(p, 'SampleIndex', [], @isnumeric);
			addParameter(p, 'Window', [], @isnumeric);
			addParameter(p, 'WindowReference', 'StartAndEnd', @ischar); % Start: window + trialStart, End: window + trialEnd, StartAndEnd: window + [trialStart, trialEnd]
			parse(p, channel, varargin{:});
			channel 			= p.Results.Channel;
			reference 			= p.Results.Reference;
			event 				= p.Results.Event;
			exclude 			= p.Results.Exclude;
			clusters 			= p.Results.Clusters;
			selectedSampleIndex	= p.Results.SampleIndex;
			window				= p.Results.Window;
			windowReference 	= p.Results.WindowReference;

			if isempty(window)
				window = [0, 0];
			end

			if ischar(reference) || ischar(event)
				reference 	= obj.DigitalEvents.(reference);
				event 		= obj.DigitalEvents.(event);
				if isempty(exclude)
					exclude = [];
				else
					exclude	= obj.DigitalEvents.(exclude);
				end
				[trialStart, trialEnd] = TetrodeRecording.FindFirstInTrial(reference, event, exclude);
			else
				trialStart = reference;
				trialEnd = event;
			end

			trialStart 	= reshape(trialStart, 1, []);
			trialEnd 	= reshape(trialEnd, 1, []);

			switch lower(windowReference)
				case 'start'
					edges = [trialStart + window(1); trialStart + window(2)];
				case 'end'
					edges = [trialEnd + window(1); trialEnd + window(2)];
				case 'startandend'
					edges = [trialStart + window(1); trialEnd(1:length(trialStart)) + window(2)];
				case 'endandstart'
					edges = [trialEnd + window(1); trialStart + window(2)];
			end
			edges = edges(:);

			if isempty(edges)
				varargout = {[], [], []};
			else
				sampleIndex = obj.Spikes(channel).SampleIndex;
				timestamps 	= obj.Spikes(channel).Timestamps;
				classes 	= obj.Spikes(channel).Cluster.Classes;

				if ~isempty(clusters)
					selected 	= ismember(classes, clusters);
					sampleIndex = sampleIndex(selected);
					timestamps 	= timestamps(selected);
				end

				if ~isempty(selectedSampleIndex)
					selected 	= ismember(sampleIndex, selectedSampleIndex);
					sampleIndex = sampleIndex(selected);
					timestamps 	= timestamps(selected);
				end

                if all(diff(edges)>0)
                    [~, ~, bins] = histcounts(timestamps, edges);
    				oddBins = rem(bins, 2) ~= 0;	% Spikes in odd bins occur between reference and event, should keep these spikes

    				timestamps 	= timestamps(oddBins);
    				sampleIndex = sampleIndex(oddBins);
    				trials 		= (bins(oddBins) + 1)/2;
                else
                    assert(mod(length(edges), 2) == 0)
                    timestampsUnique = timestamps;
                    sampleIndexUnique = sampleIndex;
                    timestamps = cell(length(edges)/2, 1);
                    sampleIndex = cell(length(edges)/2, 1);
                    trials = cell(length(edges)/2, 1);
                    for iBin = 1:length(edges)/2
                        [a, b] = isin(timestampsUnique, [edges(iBin*2-1), edges(iBin*2)], true, true);
                        timestamps{iBin} = timestampsUnique(a:b);
                        sampleIndex{iBin} = sampleIndexUnique(a:b);
                        trials{iBin} = iBin*ones(size(timestamps{iBin}));
                    end
                    timestamps = cat(2, timestamps{:});
                    sampleIndex = cat(2, sampleIndex{:});
                    trials = cat(2, trials{:});
                end

				varargout = {sampleIndex, timestamps, trials};
			end
		end

		function varargout = GetSpikesByFeature(obj, channel, polygon, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addRequired(p, 'Polygon', @isnumeric);
			addParameter(p, 'SampleIndex', [], @isnumeric);
			addParameter(p, 'Clusters', [], @isnumeric);
			parse(p, channel, polygon, varargin{:});
			channel 			= p.Results.Channel;
			polygon 			= p.Results.Polygon;
			selectedSampleIndex	= p.Results.SampleIndex;
			clusters 			= p.Results.Clusters;

			sampleIndex = obj.Spikes(channel).SampleIndex;
			timestamps 	= obj.Spikes(channel).Timestamps;
			waveforms 	= obj.Spikes(channel).Waveforms;
			classes 	= obj.Spikes(channel).Cluster.Classes;
			feature 	= obj.Spikes(channel).Feature.Coeff(:, 1:2);

			if ~isempty(clusters)
				selected 	= ismember(classes, clusters);
				sampleIndex = sampleIndex(selected);
				timestamps 	= timestamps(selected);
				feature 	= feature(selected, :);
			end

			if ~isempty(selectedSampleIndex)
				selected 	= ismember(sampleIndex, selectedSampleIndex);
				sampleIndex = sampleIndex(selected);
				timestamps 	= timestamps(selected);
				feature 	= feature(selected, :);
			end

			if ~isempty(polygon)
				selected 	= inpolygon(feature(:, 1), feature(:, 2), polygon(:, 1), polygon(:, 2));
				sampleIndex = sampleIndex(selected);
				timestamps 	= timestamps(selected);
			end

			varargout = {sampleIndex, timestamps};
		end

		function varargout = GetSpikesByThreshold(obj, channel, threshold, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addRequired(p, 'Threshold', @isnumeric);
			addParameter(p, 'SampleIndex', [], @isnumeric);
			addParameter(p, 'Clusters', [], @isnumeric);
			parse(p, channel, threshold, varargin{:});
			channel 			= p.Results.Channel;
			threshold 			= p.Results.Threshold;
			selectedSampleIndex	= p.Results.SampleIndex;
			clusters 			= p.Results.Clusters;

			t 			= obj.Spikes(channel).WaveformTimestamps;
			sampleIndex = obj.Spikes(channel).SampleIndex;
			timestamps 	= obj.Spikes(channel).Timestamps;
			waveforms 	= obj.Spikes(channel).Waveforms;
			classes 	= obj.Spikes(channel).Cluster.Classes;

			% If blackrock, convert data to 'uV'
			if strcmpi(obj.System, 'Blackrock')
				waveforms = waveforms/4;
			end

			if ~isempty(clusters)
				selected 	= ismember(classes, clusters);
				sampleIndex = sampleIndex(selected);
				timestamps 	= timestamps(selected);
				waveforms 	= waveforms(selected, :);
			end

			if ~isempty(selectedSampleIndex)
				selected 	= ismember(sampleIndex, selectedSampleIndex);
				sampleIndex = sampleIndex(selected);
				timestamps 	= timestamps(selected);
				waveforms 	= waveforms(selected, :);
			end

			if ~isempty(threshold) && threshold ~= 0
				thresholded = max(sign(threshold)*waveforms, [], 2) >= abs(threshold);
				sampleIndex = sampleIndex(thresholded);
				timestamps 	= timestamps(thresholded);
			end

			varargout = {sampleIndex, timestamps};
		end

		function varargout = GetSpikesByWaveform(obj, channel, polygon, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addRequired(p, 'Polygon', @isnumeric);
			addParameter(p, 'SampleIndex', [], @isnumeric);
			addParameter(p, 'Clusters', [], @isnumeric);
			parse(p, channel, polygon, varargin{:});
			channel 			= p.Results.Channel;
			polygon 			= p.Results.Polygon;
			selectedSampleIndex	= p.Results.SampleIndex;
			clusters 			= p.Results.Clusters;

			t 			= obj.Spikes(channel).WaveformTimestamps;
			sampleIndex = obj.Spikes(channel).SampleIndex;
			timestamps 	= obj.Spikes(channel).Timestamps;
			waveforms 	= obj.Spikes(channel).Waveforms;
			classes 	= obj.Spikes(channel).Cluster.Classes;

			% If blackrock, convert data to 'uV'
			if strcmpi(obj.System, 'Blackrock')
				waveforms = waveforms/4;
			end

			if ~isempty(clusters)
				selected 	= ismember(classes, clusters);
				sampleIndex = sampleIndex(selected);
				timestamps 	= timestamps(selected);
				waveforms 	= waveforms(selected, :);
			end

			if ~isempty(selectedSampleIndex)
				selected 	= ismember(sampleIndex, selectedSampleIndex);
				sampleIndex = sampleIndex(selected);
				timestamps 	= timestamps(selected);
				waveforms 	= waveforms(selected, :);
			end

			intersectsWithPolygon = true(length(sampleIndex), 1);
			if ~isempty(polygon)
				upSampleRate = 10;
				% Upsample waveformtimestamps
				tUp = interp1(1:length(t), t, 1:(1/upSampleRate):length(t));
				for iWaveform = 1:length(sampleIndex)
					thisWaveform = waveforms(iWaveform, :);
					thisWaveformUp = interp1(1:length(t), thisWaveform, 1:(1/upSampleRate):length(t)); % Upsample waveform
					intersectsWithPolygon(iWaveform) = nnz(inpolygon(tUp, thisWaveformUp, polygon(:, 1), polygon(:, 2))) > 0;
				end
			end

			sampleIndex = sampleIndex(intersectsWithPolygon);
			timestamps 	= timestamps(intersectsWithPolygon);

			varargout = {sampleIndex, timestamps};
		end

		function varargout = GetSpikesByHoop(obj, channel, hoop, varargin)
			p = inputParser;
			addRequired(p, 'Channel', @isnumeric);
			addRequired(p, 'Hoop', @isnumeric);
			addParameter(p, 'SampleIndex', [], @isnumeric);
			addParameter(p, 'Clusters', [], @isnumeric);
			parse(p, channel, hoop, varargin{:});
			channel 			= p.Results.Channel;
			hoop 				= p.Results.Hoop;
			selectedSampleIndex	= p.Results.SampleIndex;
			clusters 			= p.Results.Clusters;

			t 			= obj.Spikes(channel).WaveformTimestamps;
			sampleIndex = obj.Spikes(channel).SampleIndex;
			timestamps 	= obj.Spikes(channel).Timestamps;
			waveforms 	= obj.Spikes(channel).Waveforms;
			classes 	= obj.Spikes(channel).Cluster.Classes;

			% If blackrock, convert data to 'uV'
			if strcmpi(obj.System, 'Blackrock')
				waveforms = waveforms/4;
			end

			if ~isempty(clusters)
				selected 	= ismember(classes, clusters);
				sampleIndex = sampleIndex(selected);
				timestamps 	= timestamps(selected);
				waveforms 	= waveforms(selected, :);
			end

			y = hoop(1:2, 2);
			if y(1)*y(2) > 0
				threshold = sign(y(1))*min(abs(y));
				selectedSampleIndex = obj.GetSpikesByThreshold(channel, threshold, 'SampleIndex', selectedSampleIndex, 'Clusters', clusters);
			end

			if ~isempty(selectedSampleIndex)
				selected 	= ismember(sampleIndex, selectedSampleIndex);
				sampleIndex = sampleIndex(selected);
				timestamps 	= timestamps(selected);
				waveforms 	= waveforms(selected, :);
			end

			if length(hoop) == 2
				intersectsWithHoop = true(length(sampleIndex), 1);
				if ~isempty(hoop)
					for iWaveform = 1:length(sampleIndex)
						intersectsWithHoop(iWaveform) = ~isempty(polyxpoly(t, waveforms(iWaveform, :), hoop(1:2, 1), hoop(1:2, 2)));
					end
				end

				sampleIndex = sampleIndex(intersectsWithHoop);
				timestamps 	= timestamps(intersectsWithHoop);
			else
				warning('Hoop can only contain two points')
			end

			varargout = {sampleIndex, timestamps};
		end

		function varargout = GetUnitInfoFromBatchList(obj, list, iUnit)
            if size(list, 2) == 4
                thisChannel = list{iUnit, 3};
                thisCluster = list{iUnit, 4};
            else
                thisChannel = find(obj.SelectedChannels == list{iUnit, 3});
                if isempty(thisChannel)
                	error('%s: cannot find amplifier channel %d in file.', obj.GetExpName(), list{iUnit, 3})
                end
                if thisChannel ~= list{iUnit, 4}
                	error('%s: Selected amplifier channel %d maps to file channel %d, but listed file channel is %d.', obj.GetExpName(), list{iUnit, 3}, thisChannel, list{iUnit, 4})
                end
                thisCluster = list{iUnit, 5};
            end

            thisRefCluster = max(obj.Spikes(thisChannel).Cluster.Classes); % Use the last cluster is 'noise'/reference cluster

            varargout = {thisChannel, thisCluster, thisRefCluster};
		end
	end

	methods (Static)
		function previewObj = BatchPreview(showResults)
			previewObj = TetrodeRecording();
% 			dirs = uipickfiles('Prompt', 'Select (multiple) folders...');
            dirs = {};
            while true
                dirs = [dirs; uigetdirs()];
                answer = questdlg(sprintf('%i folders selected, keep adding?', length(dirs)), 'Batch Preview', 'Yes', 'No', 'Yes');
                switch answer
                    case 'Yes'
                        continue
                    case 'No'
                        break
                end
            end

			dirs = dirs(isfolder(dirs));
			for iDir = 1:length(dirs)
				files = dir(fullfile(dirs{iDir}, '**\*.rhd'));
				if ~isempty(files)
					stepSize = round(length(files)/6);
                    assert(length(unique({files.folder})) == 1)
                    dirs{iDir} = files(1).folder;
					files = {files(stepSize:stepSize:5*stepSize).name};
					sysName = 'Intan';
				else
					files = dir([dirs{iDir}, '\*.nev']);
					if ~isempty(files)
						filename = strsplit(dirs{iDir}, '\');
						filename = filename{end};
						filenameNEV = [filename, '.nev'];
						filenameNSx = [filename, '.ns5'];
						files = {filenameNEV, filenameNSx};
						sysName = 'Blackrock';
					else
						warning(['No blackrock/intan files found in folder (', dirs{iDir}, ').'])
						continue
					end
				end
				previewObj(iDir) = TetrodeRecording();
				previewObj(iDir).System = sysName;
				previewObj(iDir).Path = [dirs{iDir}, '\'];
				previewObj(iDir).Files = files;
                rig = TetrodeRecording.GetRig(previewObj(iDir).Path);
% 				try
					previewObj(iDir).Preview('Rig', rig, 'HideResults', true);
% 				catch ME
% 					warning(['Error when processing folder (', dirs{iDir}, ') - this one will be skipped.'])
% 					warning(sprintf('Error in program %s.\nTraceback (most recent at top):\n%s\nError Message:\n%s', mfilename, getcallstack(ME), ME.message))
% 				end				
			end

			if nargin < 1
				showResults = true;
			end
			if showResults
				for iDir = 1:length(dirs)
					try
						previewObj(iDir).PlotAllChannels('YLim', 'auto', 'plotMethod', 'mean');
						previewObj(iDir).ClearCache();
					catch ME
						warning(['Error when processing folder (', dirs{iDir}, ') - this one will be skipped.'])
						warning(sprintf('Error in program %s.\nTraceback (most recent at top):\n%s\nError Message:\n%s', mfilename, getcallstack(ME), ME.message))
					end
				end
            end
			% TetrodeRecording.RandomWords();
		end

		function BatchProcess(previewObj, varargin)
			p = inputParser;
			addRequired(p, 'Obj', @(x) isa(x, 'TetrodeRecording'));
			addParameter(p, 'ChunkSize', 10, @isnumeric);
			addParameter(p, 'NumSigmas', 4, @isnumeric);
			addParameter(p, 'NumSigmasReturn', [], @isnumeric);
			addParameter(p, 'NumSigmasReject', [], @isnumeric);
			addParameter(p, 'WaveformWindow', [-5, 5], @isnumeric);
			addParameter(p, 'WaveformFeatureWindow', [-0.5, 0.5], @isnumeric);
			addParameter(p, 'FeatureMethod', 'WaveletTransform', @ischar);
			addParameter(p, 'ClusterMethod', 'kmeans', @ischar);
			addParameter(p, 'Dimension', 10, @isnumeric);
			addParameter(p, 'Prefix', 'tr_', @ischar);
			addParameter(p, 'SavePath', '', @ischar);
			addParameter(p, 'MaxChannelsPerBatch', 32, @isnumeric)
			parse(p, previewObj, varargin{:});
			previewObj 		= p.Results.Obj;
			chunkSize 		= p.Results.ChunkSize;
			numSigmas 		= p.Results.NumSigmas;
			numSigmasReturn = p.Results.NumSigmasReturn;
			numSigmasReject = p.Results.NumSigmasReject;
			waveformWindow 	= p.Results.WaveformWindow;
			waveformFeatureWindow 	= p.Results.WaveformFeatureWindow;
			featureMethod 	= p.Results.FeatureMethod;
			clusterMethod 	= p.Results.ClusterMethod;
			dimension 		= p.Results.Dimension;
			prefix 			= p.Results.Prefix;
			savePath 		= p.Results.SavePath;
			maxChannelsPerBatch = p.Results.MaxChannelsPerBatch;

			selectedChannels = {previewObj.SelectedChannels};
			allPaths = {previewObj.Path};
			for iDir = 1:length(selectedChannels)
				rig = TetrodeRecording.GetRig(allPaths{iDir});
				if rig == 1
                    if isfield(previewObj(iDir).ChannelMap, 'Rig1')
                        channelsOnRig = previewObj(iDir).ChannelMap.Rig1;
                    else
                        channelsOnRig = NaN;
                    end
				elseif rig == 2
                    if isfield(previewObj(iDir).ChannelMap, 'Rig2')
                        channelsOnRig = previewObj(iDir).ChannelMap.Rig2;
                    else
                        channelsOnRig = NaN;
                    end
				end
				channels = selectedChannels{iDir};
				if ~isempty(channels)
% 					try
						TetrodeRecording.TTS(['Processing folder ', num2str(iDir), '/', num2str(length(selectedChannels)), ':\n']);
						remainingChannels = channels;
						while length(remainingChannels) > maxChannelsPerBatch
							batchChannels = remainingChannels(1:maxChannelsPerBatch);
							remainingChannels = remainingChannels(maxChannelsPerBatch+1:end);
							fprintf(1, '\tProcessing batch with %i channels...\n', length(batchChannels));
							TetrodeRecording.ProcessFolder(allPaths{iDir}, savePath, chunkSize, batchChannels, channelsOnRig, numSigmas, numSigmasReturn, numSigmasReject, waveformWindow, waveformFeatureWindow, featureMethod, clusterMethod, dimension, prefix, rig);
						end
						fprintf(1, '\tProcessing batch with %i channels...\n', length(remainingChannels));
						TetrodeRecording.ProcessFolder(allPaths{iDir}, savePath, chunkSize, remainingChannels, channelsOnRig, numSigmas, numSigmasReturn, numSigmasReject, waveformWindow, waveformFeatureWindow, featureMethod, clusterMethod, dimension, prefix, rig);
% 					catch ME
% 						warning(['Error when processing folder (', allPaths{iDir}, ') - this one will be skipped.'])
% 						warning(sprintf('Error in program %s.\nTraceback (most recent at top):\n%s\nError Message:\n%s', mfilename, getcallstack(ME), ME.message))
% 					end
				end
			end
			TetrodeRecording.RandomWords();
		end

		function ProcessFolder(thisPath, savePath, chunkSize, channels, channelsOnRig, numSigmas, numSigmasReturn, numSigmasReject, waveformWindow, waveformFeatureWindow, featureMethod, clusterMethod, dimension, prefix, rig)
			tr = TetrodeRecording();
			tr.Path = thisPath;
			files = dir([tr.Path, '*.rhd']);
			if ~isempty(files)
				tr.System = 'Intan';
				tr.Files = {files.name};
			else
				files = dir([tr.Path, '*.nev']);
				if ~isempty(files)
					filename = strsplit(tr.Path, '\');
					filename = filename{end - 1};
					filenameNEV = [filename, '.nev'];
					filenameNSx = [filename, '.ns5'];
					tr.Files = {filenameNEV, filenameNSx};
					tr.System = 'Blackrock';
				else
					warning(['No blackrock/intan files found in folder (', tr.Path, ').'])
					return
				end
			end

			tr.ReadFiles(chunkSize, 'Rig', rig, 'Channels', channels, 'ChannelsOnRig', channelsOnRig, 'NumSigmas', numSigmas, 'NumSigmasReturn', numSigmasReturn, 'NumSigmasReject', numSigmasReject, 'WaveformWindow', waveformWindow);
			tr.SpikeSort([], 'FeatureMethod', featureMethod, 'ClusterMethod', clusterMethod, 'Dimension', dimension);
			TetrodeRecording.BatchSave(tr, 'Prefix', prefix, 'DiscardData', false, 'MaxChannels', 5, 'SavePath', savePath);
		end

		function varargout = BatchLoad(expNames)
			iExp = [];
			if nargin < 1
                files = {};
                while true
                    [newFiles, newPath] = uigetfile({'*.mat', 'MAT-Files'}, MultiSelect="on");
                    if ~iscell(newFiles)
                        newFiles = {newFiles};
                    end
                    files = [files; cellfun(@(f) [newPath, f], newFiles, UniformOutput=false)'];
                    answer = questdlg(sprintf('%i files selected, keep adding?', length(files)), 'Batch Preview', 'Yes', 'No', 'Yes');
                    switch answer
                        case 'Yes'
                            continue
                        case 'No'
                            break
                    end
                end

% 				files = uipickfiles('Prompt', 'Select .mat files containing TetrodeRecording objects to load...', 'Type', {'*.mat', 'MAT-files'});
				for iFile = 1:length(files)
                    tTic = tic();
                    fprintf(1, 'Loading file: %s... ', files{iFile})
					S(iFile) = load(files{iFile}, 'tr');
                    fprintf(1, 'Done (%.1f sec).\n', toc(tTic))
				end
			else
				files = {};
				for iFile = 1:length(expNames)
                    tTic = tic();
                    if contains(expNames{iFile}, 'NEUROBIOLOGY SHARED')
                        expNames{iFile} = strrep(expNames{iFile}, 'NEUROBIOLOGY SHARED\', '');
                    end
					if (isfile(expNames{iFile}))
						files{length(files) + 1} = expNames{iFile};
                    else
                        animalName = strsplit(expNames{iFile}, '_');
                        animalName = animalName{1};
						thisFile = dir(sprintf('C:\\SERVER\\%s\\SpikeSort\\tr*%s*.mat', animalName, expNames{iFile}));
                        % dir(['C:\SERVER\**\SpikeSort\tr*', expNames{iFile}, '*.mat']);
						thisFile = thisFile(~[thisFile.isdir]);

						if length(thisFile) > 0
							iExp = [iExp, iFile];
							[~, iLongest] = max(cellfun(@length, {thisFile.name}));
							iLongest = find(cellfun(@(x) length(x) == length(thisFile(iLongest).name), {thisFile.name}));
							for i = transpose(iLongest(:))
								files{length(files) + 1} = [thisFile(i).folder, '\', thisFile(i).name];
							end
						end
                    end
                    fprintf(1, '%i files found in %f sec.\n', length(files), toc(tTic));
				end

				for iFile = 1:length(files)
					% Load files
                    tTic = tic();
                    fprintf(1, 'Loading file: %s... ', files{iFile})
					S(iFile) = load(files{iFile}, 'tr');
                    fprintf(1, 'Done (%.1f sec).\n', toc(tTic))
				end
			end
			% Merge multi-part files
			for iFile = 1:length(files)
				part = S(iFile).tr.Part;
				if nnz(part > 1) > 1
                    tr = [S.tr];
                    minPart = min(vertcat(tr.Part)); 
                    minPart = minPart(1);
					partOne = cellfun(@(tr) strcmpi(tr.Path, S(iFile).tr.Path) && ~isempty(tr.Part) && tr.Part(1) == minPart, {S.tr});
					channels = [S(iFile).tr.Spikes.Channel];
					S(partOne).tr.Spikes(channels) = S(iFile).tr.Spikes(channels);
					S(partOne).tr.Part(2) = S(partOne).tr.Part(2) - 1;
					S(iFile).tr.Part = [];
				end
			end

			partOne = cellfun(@(tr) ~isempty(tr.Part), {S.tr});

			tr = [S(partOne).tr];

			% Read channel labels from prview (ptr) files
			for iTr = 1:length(tr)
				tr(iTr).ReadChannelMapFromPreview()
			end

			varargout = {tr, iExp};
        end

        function tr = BatchLoadSimple(expNameOrFiles, intan, prefix)
        % Read multiple TR objects, assuming they're non-overlapping files (split by channel) from the same experiment.
            if nargin < 2
                intan = false;
            end

            if nargin < 3
                prefix = 'tr*';
            end
        
            % Choose files
            if nargin < 1
%                 files = uipickfiles('Prompt', 'Select .mat files containing TetrodeRecording objects to load...', 'Type', {'*.mat', 'MAT-files'});
                [files, path] = uigetfile('*.mat', MultiSelect='on');
                files = cellfun(@(f) [path, f], files, UniformOutput=false);
            elseif iscell(expNameOrFiles)
                files = expNameOrFiles;
            else
				files = {};
                tTic = tic();
                animalName = strsplit(expNameOrFiles, '_');
                animalName = animalName{1};
                if ~intan
                    thisFile = dir(sprintf('C:\\SERVER\\%s\\SpikeSort\\%s%s*.mat', animalName, prefix, expNameOrFiles));
                else
                    thisFile = dir(sprintf('C:\\SERVER\\%s\\SpikeSort\\%s%s*.mat', animalName, prefix, expNameOrFiles));
                    if isempty(thisFile)
                        thisFile = dir(sprintf('C:\\SERVER\\%s\\%s\\SpikeSort\\%s%s*.mat', animalName, expNameOrFiles, prefix, expNameOrFiles));
                    end
                end
                thisFile = thisFile(~[thisFile.isdir]);
                if ~isempty(thisFile)
                    [~, iLongest] = max(cellfun(@length, {thisFile.name}));
                    iLongest = find(cellfun(@(x) length(x) == length(thisFile(iLongest).name), {thisFile.name}));
                    for i = transpose(iLongest(:))
                        files{length(files) + 1} = [thisFile(i).folder, '\', thisFile(i).name];
                    end
                else
                    error('No files found in %f sec.', toc(tTic));
                end
                fprintf(1, '%i files found in %f sec.\n', length(files), toc(tTic));
            end
            
            % Read files
            for iFile = 1:length(files)
                tTic = tic();
                fprintf(1, 'Loading file: %s... ', files{iFile})
                S(iFile) = load(files{iFile}, 'tr');
                fprintf(1, 'Done (%.1f sec).\n', toc(tTic))
            end
            tr = TetrodeRecording.BatchMergeSimple([S.tr]);

            TetrodeRecording.RandomWords();
        end
        
        function tr = BatchMergeSimple(TR)
        % Merge multiple TR objects, assuming they're non-overlapping files (split by channel) from the same experiment.
            if length(TR) == 1
                tr = TR;
                return
            end
        
            tr = TR(1);
            for iTr = 2:length(TR)
                channels = [TR(iTr).Spikes.Channel];
                tr.Spikes(channels) = TR(iTr).Spikes(channels);
                tr.Part = vertcat(tr.Part, TR(iTr).Part);
            end
        end
        
		function BatchSave(TR, varargin)
			p = inputParser;
			addParameter(p, 'Prefix', '', @ischar);
			addParameter(p, 'DiscardData', false, @islogical);
			addParameter(p, 'MaxChannels', [], @isnumeric);
			addParameter(p, 'SavePath', '', @ischar);
			parse(p, varargin{:});
			prefix = p.Results.Prefix;
			discardData = p.Results.DiscardData;
			maxChannels = p.Results.MaxChannels;
			savePath = p.Results.SavePath;

			for iTr = 1:length(TR)
				tr = TR(iTr);
				if isempty(tr.Path)
					continue
				end

				if isempty(savePath)
                    if strcmpi(tr.System, 'intan')
                        str = strsplit(tr.Path, '\');
                        assert(isempty(str{end}))
                        numUnderscores = nnz(str{end-1} == '_');
                        switch numUnderscores
                            case 3
                                nUp = 2;
                            case 1
                                nUp = 1;
                            otherwise
                                warning('Folder %s had %i underscores? What?', str{end-1}, numUnderscores)
                                nUp = 1;
                        end
                    else
                        nUp = 1;
                    end
				    thisSavePath = [tr.Path, repmat('..\', 1, nUp), 'SpikeSort\'];
                    if ~isfolder(thisSavePath)
                        mkdir(thisSavePath)
                    end
				else
					thisSavePath = savePath;
				end

				expName = tr.GetExpName();
				if discardData
					tr.Spikes = [];
					tr.DigitalEvents = [];
                    tr.AnalogIn = [];
				end
				partition = false;
				if ~isempty(maxChannels)
					allChannels = [tr.Spikes.Channel];
					numParts = ceil(length(allChannels)/maxChannels);
					if numParts > 1
						partition = true;
					end
				end

				if partition
					spikes = tr.Spikes;
					try
						for iPart = 1:numParts
							tr.Part = [iPart, numParts];
							for iChannel = 1:length(tr.Spikes)
								for field = fieldnames(tr.Spikes)'
									tr.Spikes(iChannel).(field{1}) = [];
								end
							end
							for iChannel = allChannels((iPart - 1)*maxChannels + 1:min(length(allChannels), iPart*maxChannels))
								tr.Spikes(iChannel) = spikes(iChannel);
                            end
                            iFilePart = iPart;
                            file = sprintf('%s\\%s%s(%02d).mat', thisSavePath, prefix, expName, iFilePart);
                            while isfile(file)
                                iFilePart = iFilePart + 1;
                                file = sprintf('%s\\%s%s(%02d).mat', thisSavePath, prefix, expName, iFilePart);
                            end
                            
							save(file, 'tr', '-v7.3');
						end
					catch ME
						tr.Spikes = spikes;
						rethrow(ME)
					end
					tr.Spikes = spikes;
                else
                    file = sprintf('%s\\%s%s.mat', thisSavePath, prefix, expName);
                    iFilePart = 0;
                    while isfile(file)
                        iFilePart = iFilePart + 1;
                        file = sprintf('%s\\%s%s(%02d).mat', thisSavePath, prefix, expName, iFilePart);
                    end
					save(file, 'tr', '-v7.3');
				end
			end
		end

		%% BatchPlotSimple: function description
		function BatchPlotSimple(TR, list, varargin)
			p = inputParser;
			addParameter(p, 'Event', 'PressOn', @ischar)
			addParameter(p, 'Exclude', 'LickOn', @ischar)
			addParameter(p, 'RasterXLim', [-5, 0], @isnumeric);
			addParameter(p, 'RasterXLimStim', [-0.5, 0.5], @isnumeric);
			parse(p, varargin{:});

			for iUnit = 1:size(list, 1)
				thisAnimal = list{iUnit, 1};
				thisDate = list{iUnit, 2};
				thisExpName = [thisAnimal, '_', num2str(thisDate)];
				for iTr = 1:length(TR)
					% fprintf(1, 'Plotting: iTr = %d, %s_%d in %s\n', iTr, thisAnimal, thisDate, TR(iTr).Path)
					if strcmpi(TR(iTr).GetExpName(), thisExpName)
						[thisChannel, thisCluster, thisRefCluster] = TR(iTr).GetUnitInfoFromBatchList(list, iUnit);
						[hFigure, ~, ~, hTitle] = TR(iTr).PlotUnitSimple(thisChannel, thisCluster,...
							'Reference', 'CueOn', 'Event', p.Results.Event, 'Exclude', p.Results.Exclude,...
							'RasterXLim', p.Results.RasterXLim, 'RasterXLimStim', p.Results.RasterXLimStim,...
							'PlotType', 'Raster', 'Position', [0, 0, 0.5, 1]);
						[hFigure2] = TR(iTr).PlotUnitSimple(thisChannel, thisCluster,...
							'Reference', 'CueOn', 'Event', p.Results.Event, 'Exclude', p.Results.Exclude,...
							'RasterXLim', p.Results.RasterXLim, 'RasterXLimStim', p.Results.RasterXLimStim,...
							'PlotType', 'PETH', 'Position', [0.5, 0, 0.5, 1]);

						disp(['Saving file:', hTitle.String, ' Raster Simple ', p.Results.Event])
						print(hFigure, [hTitle.String, ' ', p.Results.Event, ' Raster Simple'], '-dpng')
						print(hFigure2, [hTitle.String, ' ', p.Results.Event, ' PETH Simple'], '-dpng')

						% input('Type anything to continue...\n');
						try
							close(hFigure)
							close(hFigure2)
						end
						break
					end
				end
			end
		end

		function BatchPlot(TR, list, varargin)
			p = inputParser;
			addParameter(p, 'Reformat', 'RasterAndPETHAndWaveform', @ischar);
			addParameter(p, 'WaveformWindow', [-0.5, 0.5], @isnumeric);
			addParameter(p, 'WaveformYLim', [-300, 300], @(x) isnumeric(x) || ischar(x));
			addParameter(p, 'RasterXLim', [-5, 0], @isnumeric);
			addParameter(p, 'ExtendedWindow', [-1, 0], @isnumeric);
			addParameter(p, 'CopyLegend', true, @islogical);
			addParameter(p, 'CopyLabel', true, @islogical);
			addParameter(p, 'PlotStim', false, @islogical);
			addParameter(p, 'PlotLick', false, @islogical);
			parse(p, varargin{:});
			reformat 		= p.Results.Reformat;
			waveformWindow 	= p.Results.WaveformWindow;
			waveformYLim 	= p.Results.WaveformYLim;
			rasterXLim 		= p.Results.RasterXLim;
			extendedWindow 	= p.Results.ExtendedWindow;
			copyLegend 		= p.Results.CopyLegend;
			copyLabel 		= p.Results.CopyLabel;
			plotStim 		= p.Results.PlotStim;
			plotLick 		= p.Results.PlotLick;
			for iUnit = 1:size(list, 1)
				thisAnimal = list{iUnit, 1};
				thisDate = list{iUnit, 2};
				thisExpName = [thisAnimal, '_', num2str(thisDate)];

				for iTr = 1:length(TR)
					if strcmpi(TR(iTr).GetExpName(), thisExpName)
						[thisChannel, thisCluster, thisRefCluster] = TR(iTr).GetUnitInfoFromBatchList(list, iUnit);
						if plotStim
							hFigure = TR(iTr).PlotChannel(thisChannel, 'PrintMode', true, 'Clusters', thisCluster, 'ReferenceCluster', thisRefCluster, 'Reference', 'CueOn', 'Event', 'PressOn', 'Exclude', 'LickOn', 'Event2', '', 'Exclude2', '', 'RasterXLim', rasterXLim, 'ExtendedWindow', extendedWindow, 'WaveformWindow', waveformWindow, 'WaveformYLim', waveformYLim, 'PlotStim', true);
						elseif plotLick
							hFigure = TR(iTr).PlotChannel(thisChannel, 'PrintMode', true, 'Clusters', thisCluster, 'ReferenceCluster', thisRefCluster, 'Reference', 'CueOn', 'Event', 'PressOn', 'Exclude', 'LickOn', 'Event2', 'LickOn', 'Exclude2', 'PressOn', 'WaveformWindow', waveformWindow, 'WaveformYLim', waveformYLim, 'RasterXLim', rasterXLim, 'ExtendedWindow', extendedWindow);
						else
							hFigure = TR(iTr).PlotChannel(thisChannel, 'PrintMode', true, 'Clusters', thisCluster, 'ReferenceCluster', thisRefCluster, 'Reference', 'CueOn', 'Event', 'PressOn', 'Exclude', 'LickOn', 'Event2', '', 'Exclude2', '', 'WaveformWindow', waveformWindow, 'WaveformYLim', waveformYLim, 'RasterXLim', rasterXLim, 'ExtendedWindow', extendedWindow, 'PlotStim', false);
						end
						TR(iTr).GUISavePlot([], [], hFigure, 'Reformat', reformat, 'CopyLegend', copyLegend, 'CopyLabel', copyLabel, 'Filename', char(sprintf("%s[ Chn%d Unit%d", TR(iTr).GetExpName(), TR(iTr).SelectedChannels(thisChannel), thisCluster)));
                        try
                            close(hFigure.Figure)
                        end
						break
					end
				end
			end
		end

		function BatchCullLowISI(TR, list, minISI)
			if nargin < 3
				minISI = 0.5;
			end

			for iUnit = 1:size(list, 1)
				thisAnimal = list{iUnit, 1};
				thisDate = list{iUnit, 2};
				thisExpName = [thisAnimal, '_', num2str(thisDate)];

				for iTr = 1:length(TR)
					if strcmpi(TR(iTr).GetExpName(), thisExpName)
						[thisChannel, thisCluster, thisRefCluster] = TR(iTr).GetUnitInfoFromBatchList(list, iUnit);
						TR(iTr).SpikeCullLowISI(thisChannel, 'Clusters', thisCluster, 'MinISI', minISI);
						break
					end
				end
			end
		end

		function PETH = BatchPETHistCounts(TR, list, varargin)
			p = inputParser;
			addParameter(p, 'PressOnsetCorrection', cell(size(TR)), @iscell); % Correct actual movement onset time (press only)
			addParameter(p, 'TrialLength', 6, @isnumeric);
			addParameter(p, 'AllowedTrialLength', [0, Inf], @isnumeric);
			addParameter(p, 'SpikeRateWindow', 100, @isnumeric); % in ms
			addParameter(p, 'SpikeRateWindowStim', 10, @isnumeric); % in ms
			addParameter(p, 'ExtendedWindow', 1, @isnumeric);
			addParameter(p, 'ExtendedWindowStim', [-1, 1], @isnumeric);
			addParameter(p, 'Press', true, @islogical); % Whether to process this event
			addParameter(p, 'Lick', false, @islogical); % Whether to process this event
			addParameter(p, 'Stim', false, @islogical); % Whether to process this event
			parse(p, varargin{:});
			pressOnsetCorrection	= p.Results.PressOnsetCorrection;
			trialLength 			= p.Results.TrialLength;
			allowedTrialLength 		= p.Results.AllowedTrialLength;
			spikeRateWindow 		= p.Results.SpikeRateWindow;
			spikeRateWindowStim 	= p.Results.SpikeRateWindowStim;
			extendedWindow 			= p.Results.ExtendedWindow;
			extendedWindowStim 		= p.Results.ExtendedWindowStim;
			press 					= p.Results.Press;
			lick 					= p.Results.Lick;
			stim 					= p.Results.Stim;

			PETH = [];

			for iUnit = 1:size(list, 1)
				thisAnimal 	= list{iUnit, 1};
				thisDate 	= list{iUnit, 2};
				thisExpName = [thisAnimal, '_', num2str(thisDate)];

				for iTr = 1:length(TR)
					if strcmpi(TR(iTr).GetExpName(), thisExpName)
						if isempty(PETH)
							iPETH = 1;
						else
							iPETH = length(PETH) + 1;
                        end

						[thisChannel, thisCluster, thisRefCluster] = TR(iTr).GetUnitInfoFromBatchList(list, iUnit);
						if press
                            try
                                [PETH(iPETH).Press, PETH(iPETH).Time, PETH(iPETH).NumTrialsPress, PETH(iPETH).PressSingleTrial] = TR(iTr).PETHistCounts(...
                                    thisChannel, 'Cluster', thisCluster,...
                                    'Event', 'PressOn', 'Exclude', 'LickOn',...
                                    'TrialLength', trialLength, 'AllowedTrialLength', allowedTrialLength, 'ExtendedWindow', extendedWindow, 'SpikeRateWindow', spikeRateWindow,...
                                    'MoveOnsetCorrection', pressOnsetCorrection{iTr});
                            catch
                                PETH(iPETH).Press = [];
                                PETH(iPETH).NumTrialsPress = 0;
                                PETH(iPETH).PressSingleTrial = [];
                            end
						end
						if lick
                            try
                                [PETH(iPETH).Lick, PETH(iPETH).Time, PETH(iPETH).NumTrialsLick, PETH(iPETH).LickSingleTrial] = TR(iTr).PETHistCounts(...
                                    thisChannel, 'Cluster', thisCluster,...
                                    'Event', 'LickOn', 'Exclude', 'PressOn',...
                                    'TrialLength', trialLength, 'AllowedTrialLength', allowedTrialLength, 'ExtendedWindow', extendedWindow, 'SpikeRateWindow', spikeRateWindow);
                            catch
                            	PETH(iPETH).Lick = [];
                            	PETH(iPETH).NumTrialsLick = 0;
                            	PETH(iPETH).LickSingleTrial = [];
                            end
						end
						if stim
							PETH(iPETH).Stim = TR(iTr).PSTHistCounts(...
								thisChannel, 'Cluster', thisCluster,...
								'ExtendedWindow', extendedWindowStim, 'SpikeRateWindow', spikeRateWindowStim);
						end

						PETH(iPETH).TrialLength = trialLength;
						PETH(iPETH).SpikeRateWindow = spikeRateWindow;
						PETH(iPETH).ExtendedWindow = extendedWindow;
						PETH(iPETH).ExpName = [thisAnimal, '_', num2str(thisDate)];
						PETH(iPETH).Channel = TR(iTr).SelectedChannels(thisChannel);
						PETH(iPETH).Cluster = thisCluster;
						PETH(iPETH).PressOnsetCorrection = pressOnsetCorrection{iTr};
						PETH(iPETH).AllowedTrialLength = allowedTrialLength;

						break
					end
				end
			end
		end

		function varargout = HeatMap(PETH, varargin)
			p = inputParser;
			addParameter(p, 'MinNumTrials', 75, @isnumeric);
			addParameter(p, 'MinSpikeRate', 15, @isnumeric);
			addParameter(p, 'Normalization', 'minmax', @ischar); % zscore, minmax, raw
			addParameter(p, 'NormalizationBaselineWindow', [-PETH(1).TrialLength, PETH(1).ExtendedWindow], @(x) isnumeric(x) && length(x) == 2); % Extend window after event
			addParameter(p, 'Sorting', 'latency', @ischar); % abs, gradient, latency
			addParameter(p, 'LatencyThreshold', 0.675, @isnumeric);
			addParameter(p, 'SortsBeforeNorms', false, @islogical); % sort before normalizing
			addParameter(p, 'Window', [-PETH(1).TrialLength, PETH(1).ExtendedWindow], @(x) isnumeric(x) && length(x) == 2); % Extend window after event
			addParameter(p, 'I', [], @isnumeric);
			addParameter(p, 'UseSameSorting', false, @islogical); % use the lever press sorting order for lick
			addParameter(p, 'Lick', false, @islogical);
			addParameter(p, 'LickMinusPress', false, @islogical);
			parse(p, varargin{:});
			minNumTrials 				= p.Results.MinNumTrials;
			minSpikeRate 				= p.Results.MinSpikeRate;
			normalization 				= p.Results.Normalization;
			normalizationBaselineWindow = p.Results.NormalizationBaselineWindow;
			sorting 					= p.Results.Sorting;
			sortsbeforeNorms 			= p.Results.SortsBeforeNorms;
			trialWindow 				= p.Results.Window;
			I 							= p.Results.I;
			useSameSorting				= p.Results.UseSameSorting;
			lick						= p.Results.Lick;
			lickMinusPress				= p.Results.LickMinusPress;

			timestamps 		= PETH(1).Time;
			selectedPress 	= [PETH.NumTrialsPress] >= minNumTrials & cellfun(@mean, {PETH.Press}) > minSpikeRate;
			if lick
				selectedLick 	= [PETH.NumTrialsLick] >= minNumTrials & cellfun(@mean, {PETH.Lick}) > minSpikeRate;
			end
			if lick && useSameSorting
				selectedPress 	= selectedPress & selectedLick;
				selectedLick 	= selectedPress;
			end
			pethPress = transpose(reshape([PETH(selectedPress).Press], length(timestamps), []));
			if lick
				pethLick = transpose(reshape([PETH(selectedLick).Lick], length(timestamps), []));
			end

			inWindow = timestamps <= trialWindow(2) & timestamps > trialWindow(1);
			pethPress = pethPress(:, inWindow);
			if lick
				pethLick  = pethLick(:, inWindow);
			end
			timestamps = timestamps(inWindow);

			baselineSamples = find(timestamps >= normalizationBaselineWindow(1) & timestamps <= normalizationBaselineWindow(2));

			% Normalize/sort PETH
			if ~sortsbeforeNorms
				pethPress = TetrodeRecording.NormalizePETH(pethPress, 'Method', normalization, 'BaselineSamples', baselineSamples);
				if lick
					pethLick  = TetrodeRecording.NormalizePETH(pethLick, 'Method', normalization, 'BaselineSamples', baselineSamples);
				end
			end

			if isempty(I)
				[pethPress, I] = TetrodeRecording.SortPETH(pethPress, 'Method', sorting, 'LatencyThreshold', p.Results.LatencyThreshold);
			else
				pethPress = pethPress(I, :);
			end	
			if lick
				if useSameSorting
					pethLick  = pethLick(I, :);
				else
					pethLick = TetrodeRecording.SortPETH(pethLick, 'Method', sorting, 'LatencyThreshold', p.Results.LatencyThreshold);
				end
			end

			IFull = find(selectedPress);
			IFull = IFull(I);
			varargout = {pethPress, I, IFull};

			if sortsbeforeNorms
				pethPress = TetrodeRecording.NormalizePETH(pethPress, 'Method', normalization, 'BaselineSamples', baselineSamples);
				if lick
					pethLick  = TetrodeRecording.NormalizePETH(pethLick, 'Method', normalization, 'BaselineSamples', baselineSamples);
				end
			end

			if (lick && lickMinusPress)
				pethLick = pethLick - pethPress;
			end

			fMargin = 0.1;
			xMargin = 0.05;
			yMargin = 0.03;
			w = 1 - 2*fMargin - 2*xMargin;
			h = 1 - 2*fMargin - 4*yMargin;
			if lick
				hPress = h*size(pethPress, 1)/(size(pethPress, 1) + size(pethLick, 1));
				hLick  = h*size(pethLick, 1)/(size(pethPress, 1) + size(pethLick, 1));
			else
				hPress = h;
			end
			hFigure = figure('DefaultAxesFontSize', 16);
			% if lick
			% 	hAxesPress = subplot('Position', [fMargin + xMargin, fMargin + 3*yMargin + hLick, w, hPress]);
			% else
			% 	hAxesPress = subplot('Position', [fMargin + xMargin, fMargin + yMargin, w, hPress]);
			% end

			if lick
				hAxesPress = subplot(1, 2, 1);
			else
				hAxesPress = axes(hFigure);
			end
			image(hAxesPress, pethPress, 'CDataMapping','scaled');

			colorbar('Peer', hAxesPress, 'Location', 'EastOutside');
			if ~strcmpi('raw', normalization)
				caxis(hAxesPress, [-6, 6]);
			end
			colormap(hAxesPress, 'jet')

			set(hAxesPress, 'XTick', find(ismember(timestamps, -100:2:100)))
			set(hAxesPress, 'XTickLabel', num2cell(timestamps(hAxesPress.XTick)))
			set(hAxesPress, 'XTickMode', 'manual')
			set(hAxesPress, 'XGrid', 'on')
			set(hAxesPress, 'GridAlpha', 1)
			set(hAxesPress, 'GridColor', 'w')
			set(hAxesPress, 'GridLineStyle', '--')
			set(hAxesPress, 'YTick', unique([1:100:sum(selectedPress), sum(selectedPress)]))
			set(hAxesPress, 'YTickMode', 'manual')
			set(hAxesPress, 'YDir', 'reverse')

			xlabel(hAxesPress, 'Time relative to lever-press (s)')
			ylabel(hAxesPress, 'Unit')
			title(hAxesPress, 'Lever Press')

			if lick
				% hAxesLick = subplot('Position', [fMargin + xMargin, fMargin + yMargin, w, hLick]);
				hAxesLick = subplot(1, 2, 2);

				image(hAxesLick, pethLick, 'CDataMapping','scaled');

				colorbar('Peer', hAxesLick, 'Location', 'EastOutside');
				if ~strcmpi('raw', normalization)
					caxis(hAxesLick, [-6, 6]);
				end
				colormap(hAxesLick, 'jet')

				set(hAxesLick, 'XTick', find(ismember(timestamps, -100:2:100)))
				set(hAxesLick, 'XTickLabel', num2cell(timestamps(hAxesPress.XTick)))
				set(hAxesLick, 'XTickMode', 'manual')
				set(hAxesLick, 'XGrid', 'on')
				set(hAxesLick, 'GridAlpha', 1)
				set(hAxesLick, 'GridColor', 'w')
				set(hAxesLick, 'GridLineStyle', '--')
				set(hAxesLick, 'YTick', unique([1:100:sum(selectedLick), sum(selectedLick)]))
				set(hAxesLick, 'YTickMode', 'manual')
				set(hAxesLick, 'YDir', 'reverse')

				xlabel(hAxesLick, 'Time relative to lick (s)')
				ylabel(hAxesLick, 'Unit')
				title(hAxesLick, 'Lick')
			end
		end

		function varargout = HeatMapStim(PETH, varargin)
			p = inputParser;
			addParameter(p, 'MinNumTrials', 50, @isnumeric);
			addParameter(p, 'MinNumTrains', 15, @isnumeric);
			addParameter(p, 'MinSpikeRate', 15, @isnumeric);
			addParameter(p, 'Sorting', 'latency', @ischar); % abs, gradient, latency, none
			addParameter(p, 'LatencyThreshold', 0.675, @isnumeric);
			addParameter(p, 'Normalization', 'zscore', @ischar); % zscore, minmax, raw
			addParameter(p, 'NormalizationBaselineWindow', [-PETH(1).TrialLength, PETH(1).ExtendedWindow], @(x) isnumeric(x) && length(x) == 2); % Extend window after event
			addParameter(p, 'NormalizationStim', 'zscore', @ischar); % zscore, minmax, raw
			addParameter(p, 'NormalizationBaselineWindowStim', [-1, 0], @(x) isnumeric(x) && length(x) == 2); % Window relative to `On
			addParameter(p, 'Window', [-PETH(1).TrialLength, PETH(1).ExtendedWindow], @(x) isnumeric(x) && length(x) == 2); % Basically XLim for Press PETH
			addParameter(p, 'WindowStim', [-1, 1], @isnumeric);
			addParameter(p, 'StimTrainTypes', [1910, 1606, 1604], @isnumeric);
			addParameter(p, 'CLimStim', [-6, 6], @(x) isnumeric(x) || ischar(x));
			addParameter(p, 'CLimPress', [-6, 6], @(x) isnumeric(x) || ischar(x));
			parse(p, varargin{:});
			minNumTrials 					= p.Results.MinNumTrials;
			minNumTrains 					= p.Results.MinNumTrains;
			minSpikeRate 					= p.Results.MinSpikeRate;
			sorting 						= p.Results.Sorting;
			latencyThreshold				= p.Results.LatencyThreshold;
			normalization 					= p.Results.Normalization;
			normalizationBaselineWindow 	= p.Results.NormalizationBaselineWindow;
			normalizationStim				= p.Results.NormalizationStim;
			normalizationBaselineWindowStim = p.Results.NormalizationBaselineWindowStim;
			windowPress						= p.Results.Window;
			windowStim 						= p.Results.WindowStim;
			stimTrainTypes 					= p.Results.StimTrainTypes;
			cLimStim 						= p.Results.CLimStim;
			cLimPress 						= p.Results.CLimPress;

			numSubplots = length(stimTrainTypes) + 1;

			fMargin = 0.05;
			spacing = 0.005;
			w = 1 - 2*fMargin - (numSubplots - 1)*spacing;
			w1 = w/numSubplots;
			h = 1 - 2*fMargin;

			hFigure = figure('DefaultAxesFontSize', 14);
			hAxesPress = subplot('Position', [fMargin, fMargin, w1, h]);
			for iTrainType = 1:length(stimTrainTypes)
				hAxesStim(iTrainType) = subplot('Position', [fMargin + (w1 + spacing) * iTrainType, fMargin, w1, h]);
				title(hAxesStim(iTrainType), num2str(stimTrainTypes(iTrainType)));
			end

			% First process PETH for press
			timestampsPress = PETH(1).Time;
			selectedPress 	= [PETH.NumTrialsPress] >= minNumTrials & cellfun(@mean, {PETH.Press}) > minSpikeRate;
			pethPress = transpose(reshape([PETH(selectedPress).Press], length(timestampsPress), []));
			inWindow = timestampsPress <= windowPress(2) & timestampsPress > windowPress(1);
			timestampsPress = timestampsPress(inWindow);
			baselineSamples = find(timestampsPress >= normalizationBaselineWindow(1) & timestampsPress <= normalizationBaselineWindow(2));

			% Normalize
			pethPress = TetrodeRecording.NormalizePETH(pethPress, 'Method', normalization, 'BaselineSamples', baselineSamples);

			% Sort
			[~, I] = TetrodeRecording.SortPETH(pethPress(:, inWindow), 'Method', sorting, 'LatencyThreshold', latencyThreshold);
			pethPress = pethPress(I, :);

			iBPL = find(selectedPress);
			iBPL = iBPL(I);

			varargout = {iBPL};

			% Plot Press PETH
			image(hAxesPress, pethPress(:, inWindow), 'CDataMapping','scaled');

			colorbar('Peer', hAxesPress, 'Location', 'EastOutside');
			if ~strcmpi('raw', normalization)
				caxis(hAxesPress, cLimPress);
			end
			colormap(hAxesPress, 'jet')
			set(hAxesPress, 'XTick', find(ismember(timestampsPress, -100:2:100)))
			set(hAxesPress, 'XTickLabel', num2cell(timestampsPress(hAxesPress.XTick)))
			title(hAxesPress, 'Lever Press')
			ylabel(hAxesPress, 'Unit')
			xlabel(hAxesPress, 'Time (Press = 0)')

			% Plot PSTH for each train type
			for iTrainType = 1:length(stimTrainTypes)
				timestampsStim{iTrainType} = [];
				numTrains{iTrainType} = [];
				trainLength{iTrainType} = round(stimTrainTypes(iTrainType)/100)/10;
				numPulses{iTrainType} = stimTrainTypes(iTrainType) - trainLength{iTrainType}*1000;
				pulseOn{iTrainType} = [];
				pulseOff{iTrainType} = [];
				psth{iTrainType} = [];
				numSamples{iTrainType} = (trainLength{iTrainType} + 2)*100;
				for iPETH = find(selectedPress)
					i = find([PETH(iPETH).Stim.TrainType] == stimTrainTypes(iTrainType));
					
					if ~isempty(i)
						Stim = PETH(iPETH).Stim(i);
					end

					hasEnoughTrains	= Stim.NumTrains >= minNumTrains;

					% Stim exists for this unit
					if hasEnoughTrains && ~isempty(i)
						% These things are filled once
						if isempty(timestampsStim{iTrainType})
							timestampsStim{iTrainType} = Stim.Timestamps;
						end
						if isempty(pulseOn{iTrainType})
							pulseOn{iTrainType} = Stim.PulseOn;
						end
						if isempty(pulseOff{iTrainType})
							pulseOff{iTrainType} = Stim.PulseOff;
						end

						% These are accumulated data
						if isempty(psth{iTrainType})
							psth{iTrainType} = Stim.SpikeRate;
						else
							psth{iTrainType} = [psth{iTrainType}; Stim.SpikeRate];
						end
						numTrains{iTrainType} = [numTrains{iTrainType}, Stim.NumTrains];
					else
						psth{iTrainType} = [psth{iTrainType}; nan(1, numSamples{iTrainType})];
						if hasEnoughTrains
							numTrains{iTrainType} = [numTrains{iTrainType}, 0];
						else
							numTrains{iTrainType} = [numTrains{iTrainType}, Stim.NumTrains];
						end
					end
				end

				% Plot this train, choo choo
				% Normalize
				inWindowStim = timestampsStim{iTrainType} <= (windowStim(2) + trainLength{iTrainType}) & timestampsStim{iTrainType} >= windowStim(1);
				baselineSamplesStim{iTrainType} = find(timestampsStim{iTrainType} >= normalizationBaselineWindowStim(1) & timestampsStim{iTrainType} <= normalizationBaselineWindowStim(2));
				psth{iTrainType} = TetrodeRecording.NormalizePSTH(psth{iTrainType}, 'Method', normalizationStim, 'BaselineSamples', baselineSamplesStim{iTrainType});
				% Plot
				image(hAxesStim(iTrainType), psth{iTrainType}(I, inWindowStim), 'CDataMapping','scaled');

				colorbar('Peer', hAxesStim(iTrainType), 'Location', 'EastOutside');
				if ~strcmpi('raw', normalizationStim)
					caxis(hAxesStim(iTrainType), cLimStim);
				end
				colormap(hAxesStim(iTrainType), 'jet')

				xlabel(hAxesStim(iTrainType), 'Time (TrainOn = 0)')
				set(hAxesStim(iTrainType), 'XTick', find(ismember(round(timestampsStim{iTrainType}(inWindowStim)*100)/100, round([pulseOn{iTrainType}, pulseOff{iTrainType}]*100)/100)))
				set(hAxesStim(iTrainType), 'XTickLabel', num2cell(timestampsStim{iTrainType}(hAxesStim(iTrainType).XTick)))
				title(hAxesStim(iTrainType), ['StimType - ', num2str(stimTrainTypes(iTrainType))])
            end

            % Common formatting
			set([hAxesPress, hAxesStim], 'XTickMode', 'manual')
			set([hAxesPress, hAxesStim], 'XGrid', 'on')
			set([hAxesPress, hAxesStim], 'GridAlpha', 1)
			set(hAxesPress, 'GridColor', 'w')
			set(hAxesStim, 'GridColor', 'g')
			set([hAxesPress, hAxesStim], 'GridLineStyle', '--')
			set([hAxesPress, hAxesStim], 'YTick', unique([1:25:sum(selectedPress), sum(selectedPress)]))
			set([hAxesPress, hAxesStim], 'YTickMode', 'manual')
			set([hAxesPress, hAxesStim], 'YDir', 'reverse')
        end

        % Ignoring stim pattern, only plot the first stim.
		function varargout = HeatMapStimSimple(PETH, varargin)
			p = inputParser;
			addParameter(p, 'MinNumTrials', 50, @isnumeric);
			addParameter(p, 'MinSpikeRate', 15, @isnumeric);
			addParameter(p, 'Sorting', 'latency', @ischar); % abs, gradient, latency, none
			addParameter(p, 'LatencyThreshold', 0.675, @isnumeric);
			addParameter(p, 'Normalization', 'zscore', @ischar); % zscore, minmax, raw
			addParameter(p, 'NormalizationBaselineWindow', [-PETH(1).TrialLength, PETH(1).ExtendedWindow], @(x) isnumeric(x) && length(x) == 2); % Extend window after event
			addParameter(p, 'NormalizationStim', 'zscore', @ischar); % zscore, minmax, raw
			addParameter(p, 'NormalizationBaselineWindowStim', [-1, 0], @(x) isnumeric(x) && length(x) == 2); % Window relative to `On
			addParameter(p, 'Window', [-PETH(1).TrialLength, PETH(1).ExtendedWindow], @(x) isnumeric(x) && length(x) == 2); % Basically XLim for Press PETH
			addParameter(p, 'WindowStim', [-1, 0.1], @isnumeric);
			addParameter(p, 'CLimStim', [-6, 6], @(x) isnumeric(x) || ischar(x));
			addParameter(p, 'CLimPress', [-6, 6], @(x) isnumeric(x) || ischar(x));
			parse(p, varargin{:});
			minNumTrials 					= p.Results.MinNumTrials;
			minSpikeRate 					= p.Results.MinSpikeRate;
			sorting 						= p.Results.Sorting;
			latencyThreshold				= p.Results.LatencyThreshold;
			normalization 					= p.Results.Normalization;
			normalizationBaselineWindow 	= p.Results.NormalizationBaselineWindow;
			normalizationStim				= p.Results.NormalizationStim;
			normalizationBaselineWindowStim = p.Results.NormalizationBaselineWindowStim;
			windowPress						= p.Results.Window;
			windowStim 						= p.Results.WindowStim;
			cLimStim 						= p.Results.CLimStim;
			cLimPress 						= p.Results.CLimPress;

			numSubplots = 2;

			fMargin = 0.05;
			spacing = 0.005;
			w = 1 - 2*fMargin - (numSubplots - 1)*spacing;
			w1 = w/numSubplots;
			h = 1 - 2*fMargin;

			hFigure = figure('DefaultAxesFontSize', 14);
			hAxesPress = subplot(1, 2, 1);
			hAxesStim = subplot(1, 2, 2);

			% First process PETH for press
			timestampsPress = PETH(1).Time;
			selectedPress 	= [PETH.NumTrialsPress] >= minNumTrials & cellfun(@mean, {PETH.Press}) > minSpikeRate;
			pethPress = transpose(reshape([PETH(selectedPress).Press], length(timestampsPress), []));
			inWindow = timestampsPress <= windowPress(2) & timestampsPress > windowPress(1);
			timestampsPress = timestampsPress(inWindow);

			% Normalize
			baselineSamples = timestampsPress >= normalizationBaselineWindow(1) & timestampsPress <= normalizationBaselineWindow(2);
			pethPress = TetrodeRecording.NormalizePETH(pethPress, 'Method', normalization, 'BaselineSamples', baselineSamples);

			% Sort
			[~, I] = TetrodeRecording.SortPETH(pethPress(:, inWindow), 'Method', sorting, 'LatencyThreshold', latencyThreshold);
			pethPress = pethPress(I, :);

			iBPL = find(selectedPress);
			iBPL = iBPL(I);

			varargout = {iBPL};

			% Plot Press PETH
			image(hAxesPress, pethPress(:, inWindow), 'CDataMapping','scaled');

			colorbar('Peer', hAxesPress, 'Location', 'EastOutside');
			if ~strcmpi('raw', normalization)
				caxis(hAxesPress, cLimPress);
			end
			colormap(hAxesPress, 'jet')
			set(hAxesPress, 'XTick', find(ismember(timestampsPress, -100:2:100)))
			set(hAxesPress, 'XTickLabel', num2cell(timestampsPress(hAxesPress.XTick)))
			title(hAxesPress, 'Lever Press')
			ylabel(hAxesPress, 'Unit')
			xlabel(hAxesPress, 'Time (Press = 0)')

			% Plot PSTH for stim
            % Calculate weighted average for all stim types.
            Stim = PETH(1).Stim(1);
            spikeRateWindowStim = (Stim.Timestamps(end) - Stim.Timestamps(1)) / (length(Stim.Timestamps) - 1);
            numSamplesPSTH = round(diff(windowStim) / spikeRateWindowStim) + 1;
            psth = zeros(length(selectedPress), numSamplesPSTH);
            psthNormalized = zeros(size(psth));
            numTrains = zeros(sum(selectedPress), 1);
            timestampsStim = zeros(size(psth));
			for iPETH = find(selectedPress)
                % Consolidate all stim types in to one PSTH.
                for iStimType = 1:length(PETH(iPETH).Stim)
                    Stim = PETH(iPETH).Stim(iStimType);
                    inStimWindow = Stim.Timestamps >= windowStim(1) & Stim.Timestamps <= windowStim(2);
                    psth(iPETH, :) = psth(iPETH, :) + Stim.NumTrains * Stim.SpikeRate(inStimWindow);
                    
                    % Normalize
                    baselineSamplesStim = Stim.Timestamps >= normalizationBaselineWindowStim(1) & Stim.Timestamps <= normalizationBaselineWindowStim(2);
                    normalizedSpikeRate = TetrodeRecording.NormalizePSTH(Stim.SpikeRate(inStimWindow), 'Method', normalizationStim, 'BaselineSamples', baselineSamplesStim);
                    psthNormalized(iPETH, :) = psthNormalized(iPETH, :) + Stim.NumTrains * normalizedSpikeRate;
                    
                    % Timestamps
                    timestampsStim(iPETH, :) = timestampsStim(iPETH, :) + Stim.NumTrains * Stim.Timestamps(inStimWindow);
                end
                numTrains(iPETH) = sum([PETH(iPETH).Stim.NumTrains]);
                psth(iPETH, :) = psth(iPETH, :) ./ numTrains(iPETH);
                psthNormalized(iPETH, :) = psthNormalized(iPETH, :) ./ numTrains(iPETH);
                timestampsStim(iPETH, :) = timestampsStim(iPETH, :) ./ numTrains(iPETH);
			end

			% Plot this train, choo choo
			% Plot
			image(hAxesStim, psthNormalized(I, :), 'CDataMapping','scaled');

			colorbar('Peer', hAxesStim, 'Location', 'EastOutside');
			if ~strcmpi('raw', normalizationStim)
				caxis(hAxesStim, cLimStim);
			end
			colormap(hAxesStim, 'jet')

			xlabel(hAxesStim, 'Time (TrainOn = 0)')
            timestampsStim = mean(timestampsStim, 1);
            [~, I] = min(abs(timestampsStim - windowStim(2)));
            xtickPos = [find(timestampsStim == 0), I];
            xtickLabels = num2cell(timestampsStim(xtickPos));
            set(hAxesStim, 'XTick', xtickPos)
            set(hAxesStim, 'XTickLabel', xtickLabels)
            
            % Common formatting
			set([hAxesPress, hAxesStim], 'XTickMode', 'manual')
			set([hAxesPress, hAxesStim], 'XGrid', 'on')
			set([hAxesPress, hAxesStim], 'GridAlpha', 1)
			set(hAxesPress, 'GridColor', 'w')
			set(hAxesStim, 'GridColor', 'g')
			set([hAxesPress, hAxesStim], 'GridLineStyle', '--')
			set([hAxesPress, hAxesStim], 'YTick', unique([1:25:sum(selectedPress), sum(selectedPress)]))
			set([hAxesPress, hAxesStim], 'YTickMode', 'manual')
			set([hAxesPress, hAxesStim], 'YDir', 'reverse')
		end

		function varargout = SortPETH(peth, varargin)
			p = inputParser;
			addParameter(p, 'Method', 'latency', @ischar); % abs, gradient, latency
			addParameter(p, 'LatencyThreshold', 0.675, @isnumeric);
			parse(p, varargin{:});
			method 				= p.Results.Method;
			latencyThreshold 	= p.Results.LatencyThreshold;

            if isempty(peth)
                varargout = {peth, [], []};
                return
            end
            
			switch lower(method)
				% Sort by max(abs(trace))
				case 'abs'
					[~, I] = sort(max(abs(peth), [], 2));
				% Sort by max(diff(trace))
				case 'gradient'
					[~, I] = sort(max(transpose(abs(diff(transpose(peth)))), [], 2));
				% Sort by how fast gradients change
				case 'latency'
					% Because the grad student is dumb
					for iCell = 1:size(peth, 1)
						thisPeth = peth(iCell, :);
						% thisSigma = nanmedian(abs(thisPeth))/0.6745;
						thisSigma = std(thisPeth);
						thisZScoredPeth = (thisPeth - mean(thisPeth))/thisSigma;
                        changeTime = find(abs(thisZScoredPeth) >= latencyThreshold*max(abs(thisZScoredPeth)), 1);
                        if (isempty(changeTime))
                            whenDidFiringRateChange(iCell) = size(peth, 2);
                        else
                            whenDidFiringRateChange(iCell) = changeTime;
                            whenDidFiringRateChange(iCell) = whenDidFiringRateChange(iCell)*sign(thisZScoredPeth(whenDidFiringRateChange(iCell)));
                        end
					end
					[whenDidFiringRateChange, I] = sort(whenDidFiringRateChange);
					I = flip(I);
                case 'raw'
                    I = 1:size(peth, 1);
                    whenDidFiringRateChange = repmat(size(peth, 2), size(peth, 1), 1);
			end

			peth = peth(I, :);

			varargout = {peth, I, whenDidFiringRateChange};
		end

		function peth = NormalizePETH(peth, varargin)
			p = inputParser;
			addParameter(p, 'Method', 'zscore', @ischar); % zscore, minmax
			addParameter(p, 'BaselineSamples', [], @(x) isnumeric(x) || islogical(x)); % zscore, minmax
			parse(p, varargin{:});
			method = p.Results.Method;
			samples = p.Results.BaselineSamples;

			if isempty(samples)
				samples = 1:length(peth, 2);
			end

			for iCell = 1:size(peth, 1)
				thisPeth = peth(iCell, :);
				switch lower(method)
					case 'zscore'
						thisSigma = std(thisPeth(samples));
						thisMean = mean(thisPeth(samples));
						peth(iCell, :) = (thisPeth - thisMean)/thisSigma;
					case 'minmax'
						peth(iCell, :) = (thisPeth - min(thisPeth(samples)))/(max(thisPeth(samples)) - min(thisPeth(samples)));
					otherwise
						peth(iCell, :) = thisPeth;
				end
			end
		end

		function psth = NormalizePSTH(psth, varargin)
			p = inputParser;
			addParameter(p, 'Method', 'zscore', @ischar); % zscore, minmax
			addParameter(p, 'BaselineSamples', [], @(x) isnumeric(x) || islogical(x));
			parse(p, varargin{:});
			method = p.Results.Method;
			samples = p.Results.BaselineSamples;

			if isempty(samples)
				samples = 1:length(psth, 2);
			end

			switch lower(method)
				case 'zscore'
					thisSigma = nanstd(psth(:, samples), 0, 2);
					thisMean = nanmean(psth(:, samples), 2);
					psth = (psth - thisMean)./thisSigma;
				case 'minmax'
					peth = (psth - min(psth(:, samples), [], 2,'omitnan'))./(max(psth(:, samples), [], 2,'omitnan') - min(psth(:, samples), [], 2,'omitnan'));
				otherwise
					psth = psth;
			end

		end

		function [thisColor, thisStyle] = GetColorAndStyle(iClass, varargin)
			p = inputParser;
			addParameter(p, 'Colors', 'rgbmyck', @ischar);
			addParameter(p, 'Styles', {'-', '--', ':', '-.'}, @iscell);
			parse(p, varargin{:});
			colors 	= p.Results.Colors;
			styles 	= p.Results.Styles;

			iStyle = ceil(iClass/length(colors));
			iColor = mod(iClass, length(colors));
			if iColor == 0
				iColor = length(colors);
			end
			thisColor = colors(iColor);
			thisStyle = styles{iStyle};
		end

		function a = ReadQString(fid)
			% Read Qt style QString.  The first 32-bit unsigned number indicates the length of the string (in bytes).  If this number equals 0xFFFFFFFF, the string is null.
			a = '';
			length = fread(fid, 1, 'uint32');
			if length == hex2num('ffffffff')
				return;
			end
			% convert length from bytes to 16-bit Unicode words
			length = length / 2;

			for i=1:length
				a(i) = fread(fid, 1, 'uint16');
			end
		end

        function [eventOn, eventOff] = FindEdges(event, t, varargin)
            p = inputParser();
            p.addParameter('StartingHighCountsAsOn', true, @islogical)
            p.parse(varargin{:})
            startingHighCountsAsOn = p.Results.StartingHighCountsAsOn;

            % Convet to digital if needed
            if ~islogical(event)
                assert(isnumeric(event));
                event = event > 0;
            end
            eventOn = strfind(event, [false, true]) + 1;
            eventOff = strfind(event, [true, false]) + 1;

            if startingHighCountsAsOn && event(1) == true
                eventOn = [1, eventOn];
            end

            if ~isempty(t)
                eventOn = t(eventOn);
                eventOff = t(eventOff);
            end
		end

		function BatchProcessStimData(TR, PTR, varargin)
			p = inputParser;
			addParameter(p, 'Window', [-20, 20], @isnumeric); % how many milliseconds before and after stim on to read.
			parse(p, varargin{:});
			readWindow = p.Results.Window * 0.001;

			for iTr = 1:length(TR)
                try
                    startTime = tic();
                    TetrodeRecording.TTS(['Processing file ', num2str(iTr), '/', num2str(length(TR)), '...']);
                    StimData = TR(iTr).ReadStimData(PTR(iTr), [TR(iTr).Spikes.Channel], 'Window', readWindow);
                    StimData = TetrodeRecording.SerializeStimData(StimData);

                    filename = strsplit(TR(iTr).Files{1}, 'nev');
                    filename = [TR(iTr).Path, '\..\SpikeSort\sd_', filename{1}, '.mat'];

                    save(filename, 'StimData', '-v7.3');

                    duration = toc(startTime);
                    TetrodeRecording.TTS([num2str(duration), ' s.\n']);
                catch
                    warning('Failed trying to preocess file');
                end
			end
		end

		% Collision test
		function StimData = SerializeStimData(StimData)
			numTrains = length(StimData.TrainOn);
			numPulses = length(StimData.StimOn);
			% maxPulseLength = ceil((max(StimData.StimOff - StimData.StimOn) + diff(StimData.Window)) * StimData.SampleRate) + 1;
			maxPulseLength = ceil(diff(StimData.Window) * StimData.SampleRate) + 1;
			numChannels = size(StimData.Data, 2);

			iPulse = 0;
			StimData.DataByPulse = zeros(numPulses, numChannels, maxPulseLength);
			StimData.TimestampByPulse = zeros(numPulses, maxPulseLength);

			for iTrain = 1:numTrains
				stimOn = StimData.StimOn;
				isPulseInTrain = (stimOn >= StimData.TrainOn(iTrain) - 0.01) & (stimOn <= StimData.TrainOff(iTrain) + 0.01);
				stimOn = stimOn(isPulseInTrain);

				for iPulseInTrain = 1:length(stimOn)
					iPulse = iPulse + 1;
					isSampleInPulse = (StimData.Timestamps(iTrain, :) >= stimOn(iPulseInTrain) + StimData.Window(1)) & (StimData.Timestamps(iTrain, :) <= stimOn(iPulseInTrain) + StimData.Window(2));
					thisPulseData = StimData.Data(iTrain, :, isSampleInPulse);
					StimData.DataByPulse(iPulse, :, 1:length(thisPulseData)) = thisPulseData;
					StimData.TimestampByPulse(iPulse, 1:length(thisPulseData)) = StimData.Timestamps(iTrain, isSampleInPulse);
				end
			end
		end

		function PlotCollisionTest(StimData, channel, varargin)
			p = inputParser;
			addParameter(p, 'StartFromTrace', 1, @isnumeric);
			addParameter(p, 'TracesPerPage', 25, @isnumeric);
			parse(p, varargin{:});
			startFromTrace	= p.Results.StartFromTrace;
			tracesPerPage 	= p.Results.TracesPerPage;

			% Normalize each pulse to this range.
			yLim = [-500, 500];
			ySpacing = 1;

			fig = figure();
			ax = axes(fig);
			grid(ax, 'on');
			hold(ax, 'on');
			xlim(ax, [-10, 10])
			
			xlabel(ax, 'Time from StimOn (ms)')
			ylabel(ax, 'Normalized voltage')

			numPlotted = 0;

			% Normalize voltage data and align time by stimOnset;
			for iPulse = startFromTrace:length(StimData.StimOn)
				isNonZero = find(StimData.TimestampByPulse(iPulse, :));

				y = (StimData.DataByPulse(iPulse, channel, isNonZero) - yLim(1)) / (yLim(2) - yLim(1)) + iPulse * ySpacing;
				t = StimData.TimestampByPulse(iPulse, isNonZero) - StimData.StimOn(iPulse);

				plot(ax, t * 1000, squeeze(y), 'k');

				numPlotted = numPlotted + 1;
				if (numPlotted >= tracesPerPage)
					w = waitforbuttonpress();
					cla(ax);
					numPlotted = 0;
				end
			end

			hold(ax, 'off');
		end

		% Find first event after reference
		function varargout = FindFirstInTrial(reference, event, eventExclude, firstOrLast)
			if nargin < 4
				firstOrLast = 'first';
			end
			if nargin < 3
				eventExclude = [];
            end
            
            if isempty(reference) || isempty(event)
                varargout = {[], [], [], [], []};
                return
            end
            
            reference = reshape(reference, 1, []);
            event = reshape(event, 1, []);
            eventExclude = reshape(eventExclude, 1, []);
            
			edges = [reference(1:end - 1), max(event(end), reference(end))];
			[~, ~, bins] = histcounts(event, edges);
			event = event(bins ~= 0);
			bins = nonzeros(bins);
			[iReference, iEvent] = unique(bins, firstOrLast);
			reference = reference(iReference);
			event = event(iEvent);
            
            toRemove = [];
            
			if ~isempty(eventExclude)
				% Filter out trials where mouse licked before pressing
				edges = [reference; event];
				edges = edges(:);             
				[~, ~, bins] = histcounts(eventExclude, edges);
				oddBins = rem(bins, 2) ~= 0;	% Licks in odd bins occur between cue on and lever press, should exclude these trials
				toRemove = (unique(bins(oddBins)) + 1)/2;
				event(toRemove) = [];
				reference(toRemove) = [];
				iReference(toRemove) = [];
				iEvent(toRemove) = [];
			end

			varargout = {reference, event, iReference, iEvent, toRemove};
		end

		% Find last event after reference
		function varargout = FindLastInTrial(reference, event, eventExclude)
			if nargin < 3
				eventExclude = [];
			end
			[reference, event, iReference, iEvent, toRemove] = TetrodeRecording.FindFirstInTrial(reference, event, eventExclude, 'last');
			varargout = {reference, event, iReference, iEvent, toRemove};
		end

		function OnPlotChannelRefresh(~, ~, hAxes, t, waveforms, numWaveforms, numWaveformsTotal, clusterID)
			hAxes.UserData.iWaveform = hAxes.UserData.iWaveform + 1;
			iWaveform = hAxes.UserData.iWaveform;

			if iWaveform > numWaveformsTotal
				stop(hAxes.UserData.hTimer);
				delete(hAxes.UserData.hTimer);
				return
			else
				if iWaveform == 1
					xlabel(hAxes, 'Time (ms)');
					ylabel(hAxes, 'Voltage (\muV)');
					title(hAxes, 'Waveforms');
				end
				if length(hAxes.UserData.hWaveforms) < numWaveforms
					[thisColor, thisStyle] = TetrodeRecording.GetColorAndStyle(clusterID(iWaveform));
					hAxes.UserData.hWaveforms = [hAxes.UserData.hWaveforms, line(hAxes, 'XData', t, 'YData', waveforms(iWaveform, :), 'LineStyle', thisStyle, 'Color', thisColor, 'DisplayName', ['Waveform (Cluster ', num2str(clusterID(iWaveform)), ')'])];
				else
					iHandle = mod(iWaveform, numWaveforms);
					if iHandle == 0
						iHandle = numWaveforms;
					end
					hThisWaveform = hAxes.UserData.hWaveforms(iHandle);
					hThisWaveform.YData = waveforms(iWaveform, :);
					[hThisWaveform.Color, hThisWaveform.LineStyle] = TetrodeRecording.GetColorAndStyle(clusterID(iWaveform));
				end
% 				drawnow
			end	
		end

		function rig = GetRig(filepath)
			if contains(filepath, {'desmond10', 'desmond11', 'desmond12', 'daisy4', 'desmond14', 'desmond16', 'desmond18', 'daisy7', 'desmond21', 'desmond22', 'daisy9', 'daisy11', 'daisy12', 'daisy13'})
				rig = 1;
			elseif contains(filepath, {'desmond13', 'daisy5', 'desmond15', 'desmond17', 'desmond19', 'desmond20', 'daisy8', 'daisy10'})
				rig = 2;
            else
                rig = 1;
                warning('animal name not found in list, assuming rig 1');
% 				error('This version was designed for desmond12/13 daisy4/5 only');
			end
		end

		function OnKeyPress(~, evnt, hTimer)
			if isvalid(hTimer)
				if strcmpi(evnt.Key, 'space')
					switch lower(hTimer.Running)
						case 'on'
							stop(hTimer);
						case 'off'
							start(hTimer);
					end
				end
			end
		end

		function OnFigureClosed(~, ~, hTimer)
			if isvalid(hTimer)
				stop(hTimer);
				delete(hTimer);
			end
			delete(gcf);
		end

		function TTS(txt, speak)
			fprintf(1, txt);
			if nargin < 2
				speak = false;
			end
			if speak
				txt = strsplit(txt, '\');
				txt = txt{1};
% 				tts(txt);
			end
		end

		function RandomWords()
			words = {...
				'49 times, we fought that beast. It had a chicken head with duck feet, with a woman''s face too.',...
				'Every day I worry all day about what''s waiting in the bushes of love. Something''s waiting in the bushes for us, something''s waiting in the bushes of love.',...
				'Now run, run, run, jump! I can be a backpack while you run.',...
				'Rocking, rocking and rolling. Down to the beach I''m strolling. But the seagulls poke at my head, not fun! I said "Seagulls... mmgh! Stop it now!"',...
				'Some day when you are older you could get hit by a boulder. While you''re lying there screaming come help me please, the seagulls come poke your knees.',...
				'Even though it looks like it''s the future. It''s really a long long time ago when there were knights and they got into fights using sabres of light!"',...
				'Twenty nights in the ice is a long time when there''s hostiles on the hill. It''s not about what they want, you just gotta walk your walk.',...
				'They''ve got the ultimate power in the universe. Before it gets better it''s getting worse.',...
				'It''s not a satellite but it can light up the sky when it blows. Evil comes in round shapes.',...
				'I don''t care what you said to the man with the black head. Where is the rubber band? You''re ruining my plan!'...
			};
			TetrodeRecording.TTS([words{randi(length(words))}, '\n'], true)
		end
	end
end
