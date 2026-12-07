function summaryResult = OFDM_DAS_UsedFinal(options)
% Reproduce the CP-OFDM sensing measurements.
% Use opts.rxCsv for CH1 echo / CH2 Q-monitor data and opts.txReferenceMat for the archived transmit reference. 
% Equation and figure numbers refer to the following JLT manuscript.
% Cyclic-Prefix OFDM Probing for Spatial-ISI-Free Distributed Acoustic Sensing via Frequency-Domain Channel Reconstruction.
if nargin < 1 || isempty(options)
    options = struct();
end

close all;

%% Acquisition, reconstruction and display parameters
root = fileparts(mfilename('fullpath'));
cfg.rxCsv = fullfile(root, '1019_512MHzAWG_OFDM_5km_500hz1v_1G_600mV-14.5dB.csv');
% Place the raw measurement CSV in the same folder as OFDM_DAS_UsedFinal.m.
% To process the 5 V recording, replace '500hz1v' with '500hz5v' in the filename above.
cfg.rxColumn = 1;             % Echo decoder only; CH2 supplies the distance origin.
cfg.scopeRateLockTolerancePpm = 50;
cfg.resampleRatioTolerancePpm = 0.01;
cfg.rxMaxScopeSamples = Inf;
cfg.timeReferenceColumn = 2;
cfg.timeReferenceMaxScopeSamples = 2e6; % Read only a short prefix (~10 periods).
cfg.timeReferenceMinCorrelation = 0.3;
cfg.timeReferenceMinPeriods = 3;
cfg.timeReferenceDistanceOffsetM = 0;
cfg.txReferenceMat = fullfile(root, ...
    'ISACSigTx0608for5200_output', ...
    'ISACSigTx0608for5200_exact_references.mat');

cfg.FsScope = 1e9;
cfg.FsAwg = 512e6;
cfg.FsBB = 128e6;
cfg.rxBeatHz = 160e6;
cfg.ddcSign = -1;
cfg.rxRfBpfHalfPowerHz = [94e6, 226e6];
cfg.rxRfBpfOrder = 6;
cfg.c0 = 3e8;
cfg.nEff = 1.5;
cfg.linkLengthM = 5200;
cfg.repPeriodSec = 189.28125e-6;
cfg.fdeRegularizationRelative = 1e-7;
cfg.gaugeLengthM = 10;
cfg.gaugeSamp = [];
cfg.frequencyNoiseRidgeRelative = 0.02;
cfg.fusionBinBatch = 128; % Memory-bounded independent distance-bin batches.
cfg.minTimingMetricDb = 6;
cfg.frameAlignmentMinBins = 512;
cfg.frameAlignmentAmplitudeFloorRelative = 0.20;
cfg.frameAlignmentMaxDelaySamples = 80;
cfg.frameAlignmentFractionalSpanSamples = 0.75;
cfg.frameAlignmentFractionalGridPoints = 121;
cfg.frameAlignmentMaxResidualStdSamples = 0.25;
cfg.distanceScale = 1.025572181;
cfg.distanceOffsetM = -66.169357;
cfg.phaseFigureMaxTraces = 264;
cfg.phaseEnergySearchBinRange0 = [139 262];
cfg.phaseEnergyWindowM = 10;
cfg.phaseEnergyWindowBins = 13; % Fixed integer-bin support; overrides nominal width.
cfg.comparisonCommonLeftBinRange0 = [131 6480];
cfg.comparisonEdgeGuardM = 10; % ceil(10/dz) = 13 bins, 10.415967 m per end.
% For the weaker 1 V PZT vibration, set the color limits to [-1 1] rad for clearer contrast in Figures 14 and 15.
cfg.phaseHeatmapCaxisRad = [-4 4];
cfg.phaseHeatmapLocalRangeM = [40 140];

cfg.vibBandHzUser = [0, 1400];
cfg.phaseBand_Hz = [0, 1400];
cfg.phaseFilterOrder = 4;
cfg.phaseMinEndpointNoiseRatio = 2; % |C|/sqrt(complex noise variance), BOTH endpoints.
cfg.phaseTransitionGuardSigma = 3; % 0 disables the near-pi uncertainty guard.
cfg.phaseNoiseQuietGuard_s = 0.8e-6;
cfg.phaseNoiseFftLength = 1024;
cfg.localizationEdgeExcludeM = 30; % Core channel ROI before CH2 registration.
cfg.preRegistrationMarginBins = 40; % Extra channel bins per end; final common analysis range is unchanged.
cfg.vibrationMinObservedCycles = 2; % A tone needs >=2 measured cycles in the selected continuous run.
cfg.makePlots = true;
cfg.outFile = '';
unknown = setdiff(fieldnames(options),fieldnames(cfg));
if ~isempty(unknown)
    error('Unsupported receiver option: %s.',strjoin(unknown,', '));
end
names = fieldnames(options);
for k = 1:numel(names)
    cfg.(names{k}) = options.(names{k});
end
if isempty(cfg.outFile)
    [~,captureStem]=fileparts(cfg.rxCsv);
    cfg.outFile=fullfile(fileparts(cfg.rxCsv),[captureStem '_OFDM_UsedFinal_result.mat']);
end
if isempty(cfg.gaugeSamp)
    cfg.gaugeSamp = max(1,round(cfg.gaugeLengthM/(cfg.c0/cfg.nEff/(2*cfg.FsBB))));
end
assert(isscalar(cfg.gaugeSamp)&&isfinite(cfg.gaugeSamp)&& ...
    cfg.gaugeSamp>=1&&cfg.gaugeSamp==round(cfg.gaugeSamp), ...
    'gaugeSamp must be a positive integer.');
assert(isequal(cfg.phaseBand_Hz,[0 1400]) && isequal(cfg.vibBandHzUser,[0 1400]), ...
    'Phase/tone frequency range must remain [0 1400] Hz.');
assert(cfg.phaseFilterOrder == 4, 'The phase filter is fourth order.');

%% Transmit reference and RF front end (experimental setup, Sec. V)
% The QPSK bins S[k] and the CP implement Eqs. (18)-(19). 
% For these recordings, the receiver correlates CH2 with a template derived from
% the quadrature (Q) component of the AWG waveform stored in the MAT file.
% If the AWG and oscilloscope share a reference clock and a common start trigger
% with a known delay, the trigger timing can replace this Q-based estimate.
rfCachePath = [tempname '.bin'];
[rfFid,message] = fopen(rfCachePath,'w+b','ieee-le');
assert(rfFid>=0,'Cannot create RF sample cache: %s',message);
rfCleanup = onCleanup(@() cleanup_sample_cache_local(rfFid,rfCachePath));
[~,rxMeta] = read_scope_csv_column_fast_local(cfg.rxCsv,cfg.rxColumn,cfg.rxMaxScopeSamples,rfFid);
nScope = rxMeta.numericRowsRead-rxMeta.nonfiniteRowsDiscarded;
assert(rxMeta.nonfiniteRowsDiscarded==0, 'CH1 and CH2 require uninterrupted ADC sample indices.');
rxMeta.FsFromTimeColumn = NaN;
rxMeta.scopeRateLockedToNominal = false;
if isfinite(rxMeta.tInc) && rxMeta.tInc>0
    rxMeta.FsFromTimeColumn = 1/rxMeta.tInc;
    rateErrorPpm = (rxMeta.FsFromTimeColumn/cfg.FsScope-1)*1e6;
    rxMeta.scopeRateLockedToNominal = abs(rateErrorPpm)<=cfg.scopeRateLockTolerancePpm;
    if ~rxMeta.scopeRateLockedToNominal
        cfg.FsScope = rxMeta.FsFromTimeColumn;
    end
end
ref = build_ofdm_reference_local(cfg);
[subbandMasks,frequencyBandInfo] = make_frequency_bank_local(ref,cfg);
normalize_rf_cache_local(rfFid,nScope);
[sos,g] = rf_sos_local(cfg);
if nScope<=1000000
    rf = filtfilt(sos,g,read_rf_block_local(rfFid,0,nScope));
    write_rf_block_local(rfFid,0,rf);
    clear rf
else
    filter_scope_blocks_local(rfFid,nScope,sos,g);
end
normalize_rf_cache_local(rfFid,nScope);
[pRes,qRes] = bounded_resample_ratio_local( ...
    cfg.FsBB,cfg.FsScope,cfg.resampleRatioTolerancePpm);
mixRate = 1j*cfg.ddcSign*2*pi*cfg.rxBeatHz/cfg.FsScope;
rxBB = mix_resample_scope_blocks_local(rfFid,nScope,mixRate,pRes,qRes);
clear rfCleanup
rxBB = rxBB(:);
rxBB = rxBB - mean(rxBB);

%% Frame timing and distributed channel reconstruction
% The CH1 guard interval locates the first probing period. The receiver fits
% inter-frame delay drift from CH1 and uses CH2 only for distance registration.
start0 = estimate_period_start_energy_local(rxBB,ref.NrepBase,ref.fullResponseLen);
[phaseReliability,timingMetric,timingDriftInfo,spatialSelection] = ...
    reconstruct_all_frames_ofdm_local(rxBB,start0,ref,cfg,subbandMasks);
clear rxBB
nFrame = numel(timingMetric);
timingMetricDb = 10*log10(timingMetric+eps);
if median(timingMetricDb)<cfg.minTimingMetricDb
    warning('Low physical-channel/tail ratio. Check RF settings, CP timing and the transmit reference.');
end

%% Reliable differential phase and registered distance
% Sec. V applies a fourth-order 1400 Hz zero-phase lowpass, a linear
% detrend and mean removal within each finite run of Eq. (29).
phaseMapRaw = double(phaseReliability.phaseRaw);
zGauge = spatialSelection.gaugeDistanceM;
tSlow = (0:nFrame-1)*ref.NrepBase/cfg.FsBB;
FsSlow = cfg.FsBB/ref.NrepBase;
assert(1400 < FsSlow/2, '1400-Hz phase cutoff must be below slow-time Nyquist.');
phaseBreaks = false(1,nFrame); phaseBreaks(1) = true;
phaseMap = preprocess_phase_local(phaseMapRaw,tSlow,phaseBreaks,cfg,FsSlow);
phaseMap = remove_phase_dc_local(phaseMap,tSlow,phaseBreaks);
clear phaseMapRaw
[~,zGauge,timeReference] = register_second_column_distance_axis_local( ...
    spatialSelection.channelDistanceM,zGauge,spatialSelection.gaugeOriginalLeftRows-1, ...
    start0,cfg,ref);
postDspRegion = select_post_dsp_common_region_local(zGauge,timeReference,cfg,ref);
comparisonGaugeMask = postDspRegion.gaugeMask;

%% Figure 13 statistics and the center gauge used for Figure 16
phaseEnergyStats = phase_energy_statistics_figure13_local( ...
    phaseMap,zGauge,cfg,postDspRegion,timeReference.commonGaugeLeftBinIndex0);
if phaseEnergyStats.available
    phaseEnergyStats.selectedCommonLeftBinIndices0= ...
        timeReference.commonGaugeLeftBinIndex0(phaseEnergyStats.selectedBinIndices);
    phaseEnergyStats.distanceAxisSource=timeReference.usage;
end
phaseQualityInfo = struct( ...
    'observationRejectedFraction',mean(~phaseReliability.observationReliable,'all'), ...
    'processedCoverageFraction',mean(isfinite(phaseMap),'all'));
postDspRegion.possiblePhaseObservationCount=nnz(comparisonGaugeMask)*size(phaseMap,2);
postDspRegion.finitePhaseObservationCount=nnz(isfinite(phaseMap(comparisonGaugeMask,:)));
postDspRegion.phaseCoverageFraction=postDspRegion.finitePhaseObservationCount/ ...
    postDspRegion.possiblePhaseObservationCount;
centerBinResult=center_bin_vibration_local(phaseMap,zGauge,tSlow,phaseEnergyStats,cfg,ref);
if isfinite(centerBinResult.centerBinIndex)
    centerBinResult.centerCommonLeftBinIndex0= ...
        timeReference.commonGaugeLeftBinIndex0(centerBinResult.centerBinIndex);
end

if cfg.makePlots
    if isempty(cfg.phaseFigureMaxTraces) || ~isfinite(cfg.phaseFigureMaxTraces)
        phaseFigurePlotPulseIdx = 1:nFrame;
    else
        nPhasePlot = min(nFrame,max(1,round(cfg.phaseFigureMaxTraces)));
        phaseFigurePlotPulseIdx = unique(round(linspace(1,nFrame,nPhasePlot)));
    end
    phaseMapPlotProcessed = phaseMap(:,phaseFigurePlotPulseIdx);
    % Figure 13: analysis-ready, reliability-gated traces over slow time.
    figure(13);clf;set(gcf,'Name','Figure 13: CP-OFDM reliability-gated phase over slow time','NumberTitle','off');
    plot(zGauge(comparisonGaugeMask)/1e3,phaseMapPlotProcessed(comparisonGaugeMask,:),'LineWidth',0.8); grid on;
    xlabel('Distance (km)'); ylabel('Differential phase (rad)');
    title(sprintf(['Analysis-ready phase over slow time (%d/%d traces): ', ...
        '0--1400 Hz lowpass, detrended, DC removed, gated'], ...
        numel(phaseFigurePlotPulseIdx),nFrame));
    xlim(postDspRegion.plotEdgesM/1e3);
    annotate_phase_energy_figure13_local(gca,phaseEnergyStats);
    plot_phase_heatmaps_local(phaseMap,zGauge,tSlow,cfg,'CP-OFDM',postDspRegion);
    plot_center_bin_vibration_local(centerBinResult,cfg,'CP-OFDM');
end

summaryResult=make_summary_local(cfg,ref,rxMeta,nFrame,timingMetricDb, ...
    timingDriftInfo,phaseQualityInfo,zGauge,frequencyBandInfo,phaseEnergyStats,centerBinResult);
summaryResult.timeReference=timeReference;
summaryResult.postDspComparisonRegion=postDspRegion;
summaryResult.comparisonGaugeCount=postDspRegion.gaugeCount;
summaryResult.comparisonGaugeCenterRangeM=postDspRegion.gaugeCenterRangeM;
save(cfg.outFile,'summaryResult','cfg','rxMeta','phaseEnergyStats','centerBinResult', ...
    'timeReference','postDspRegion','-v7.3');
fprintf('Saved CP-OFDM phase and vibration results to %s\n',cfg.outFile);
end

function ref = build_ofdm_reference_local(cfg)
    ref = struct();
    vg = cfg.c0/cfg.nEff;
    % Eqs. (43) and (44) give a delay spacing of 1/Fs. By Eq. (4), the
    % spatial sampling interval is dz = v_g/(2 Fs). Eq. (45) gives the
    % bandwidth-limited resolving interval v_g/(2 B_occ).
    ref.dz = vg/(2*cfg.FsBB);
    ref.Mcell = round(cfg.linkLengthM/ref.dz);

    s = load(cfg.txReferenceMat,'params','references');
    if ~isfield(s,'params') || ~isfield(s,'references')
        error('Reference MAT must contain params and references.');
    end
    p = s.params;
    r = s.references;

    requiredP = {'Nfft','Lcp','Nblock','NperiodBB','activeBinMask','nOfdmBurstBB'};
    for kk = 1:numel(requiredP)
        if ~isfield(p,requiredP{kk})
            error('Reference MAT is missing params.%s.',requiredP{kk});
        end
    end
    if ~all(isfield(r,{'sOfdmUseful128MSa','sOfdmCP128MSa','ofdmDrivePeriod512MSa'}))
        error('Reference MAT must contain the useful symbol, CP block and exported Q timing waveform.');
    end
    if isfield(p,'adcRate') && abs(p.adcRate-cfg.FsBB) > 1
        error('Reference baseband rate does not match cfg.FsBB.');
    end
    if isfield(p,'fiberLen') && abs(p.fiberLen-cfg.linkLengthM) > ref.dz
        error('Reference fiber length does not match cfg.linkLengthM.');
    end
    if isfield(p,'pulsePer') && ...
            abs(p.pulsePer-cfg.repPeriodSec) > 0.25/cfg.FsBB
        error(['Reference repetition period %.9f us does not match ', ...
            'cfg.repPeriodSec %.9f us. Regenerate ISACSigTx0608for5200 ', ...
            'or update the receiver configuration.'], ...
            p.pulsePer*1e6,cfg.repPeriodSec*1e6);
    end

    ref.Nfft = p.Nfft;
    ref.Lcp = p.Lcp;
    ref.blockLen = p.Nblock;
    ref.NrepBase = p.NperiodBB;
    ref.activeBinMask = logical(p.activeBinMask(:));
    ref.sUseful = r.sOfdmUseful128MSa(:);
    ref.sOfdmCP = r.sOfdmCP128MSa(:);
    ref.qDrive = r.ofdmDrivePeriod512MSa;
    ref.fullResponseLen = p.nOfdmBurstBB+ref.Mcell-1;
    if numel(ref.sUseful) ~= ref.Nfft || numel(ref.sOfdmCP) ~= ref.blockLen
        error('OFDM reference length is inconsistent with Nfft/Lcp.');
    end
    if numel(ref.activeBinMask) ~= ref.Nfft || ~any(ref.activeBinMask)
        error('Invalid active-bin mask.');
    end
    if ref.Lcp < ref.Mcell-1
        error('CP is shorter than the distributed channel memory.');
    end
    if ref.fullResponseLen >= ref.NrepBase
        error('OFDM response overlaps the next period.');
    end

    ref.Xtx = fft(ref.sUseful,ref.Nfft);
    ref.activeBinMask = ref.activeBinMask & ...
        abs(ref.Xtx) > 1e-8*max(abs(ref.Xtx));
    ref.Xfde = build_effective_reference_spectrum_local(ref.Xtx,ref,cfg);
    % Sec. V uses the active-bin count times the subcarrier spacing for B_occ.
    ref.subcarrierSpacingHz = cfg.FsBB/ref.Nfft;
    ref.occupiedBandwidthHz = nnz(ref.activeBinMask)*ref.subcarrierSpacingHz;
end

function Xeff = build_effective_reference_spectrum_local(Xraw,ref,cfg)
    % Sec. V: S_eff[k] = S[k] R_RF[k]. Forward-backward filtering gives
    % the squared magnitude response, normalized over the DFT grid.
    fBB = (0:ref.Nfft-1).'*cfg.FsBB/ref.Nfft;
    fBB(fBB >= cfg.FsBB/2) = fBB(fBB >= cfg.FsBB/2)-cfg.FsBB;
    fRF = fBB-cfg.ddcSign*cfg.rxBeatHz;
    Wn = cfg.rxRfBpfHalfPowerHz/(cfg.FsScope/2);
    [b,a] = butter(cfg.rxRfBpfOrder,Wn,'bandpass');
    G = iir_response_at_frequency_local(b,a,fRF,cfg.FsScope);
    G = abs(G).^2;
    G = G/(max(abs(G))+eps);
    Xeff = Xraw(:).*G(:);
end

function H = iir_response_at_frequency_local(b,a,fHz,Fs)
    zInv = exp(-1j*2*pi*fHz(:)/Fs);
    num = zeros(size(zInv));
    den = zeros(size(zInv));
    for kk = 1:numel(b)
        num = num+b(kk)*zInv.^(kk-1);
    end
    for kk = 1:numel(a)
        den = den+a(kk)*zInv.^(kk-1);
    end
    H = num./(den+eps);
end

function start0 = estimate_period_start_energy_local(y,Nrep,responseLen)
    nFrame = floor(numel(y)/Nrep);
    if nFrame < 2
        error('Not enough data for period synchronization.');
    end
    frameOffsets = (0:nFrame-1)*Nrep;
    foldPow = zeros(Nrep,1);
    for first = 1:256:Nrep
        rows = (first:min(first+255,Nrep)).';
        values = reshape(y(rows+frameOffsets),numel(rows),nFrame);
        foldPow(rows) = median(abs(values).^2,2);
    end
    responseLen = min(Nrep-1,max(1,round(responseLen)));
    blankLen = Nrep-responseLen;
    responseSum = circular_forward_sum_local(foldPow,responseLen);
    totalPower = sum(foldPow);
    blankSum = totalPower-responseSum;
    metric = (responseSum/responseLen)./(blankSum/blankLen+eps);
    [~,start0] = max(metric);
end

function [phaseReliability,timingMetric,drift,spatialSelection] = ...
        reconstruct_all_frames_ofdm_local(y,start0,ref,cfg,masks)
    nFrame = floor((numel(y)-start0-ref.blockLen+1)/ref.NrepBase)+1;
    assert(nFrame>=2,'At least two complete frames are required to fit the receiver clock.');
    frameStarts = start0+(0:nFrame-1)*ref.NrepBase;
    spatialSelection = select_spatial_processing_roi_local(ref,cfg);
    channelRows = spatialSelection.channelOriginalRows;
    nDistance = numel(channelRows);
    affinePhaseRad = zeros(1,nFrame);
    observedDelaySamples = zeros(1,nFrame);
    affineAmplitude = ones(1,nFrame);
    noiseState = phase_noise_initialize_local(ref,cfg);

    % Pass 1 measures envelope delay, common phase and amplitude against the first frame; 
    % the quiet tail of each period supplies the measured PSD.
    for pp = 1:nFrame
        Hfreq = reconstruct_one_frame_ofdm_local(y,frameStarts(pp),ref,cfg);
        if pp==1
            affineReference = Hfreq;
        else
            alignInfo = align_ofdm_frame_by_envelope_local( ...
                Hfreq,affineReference,ref.activeBinMask,ref,cfg);
            affinePhaseRad(pp) = alignInfo.commonPhaseRad;
            observedDelaySamples(pp) = alignInfo.delaySamples;
            affineAmplitude(pp) = alignInfo.amplitude;
        end
        noiseState = phase_noise_update_local(noiseState,y,frameStarts(pp));
    end
    frameNumber = 0:nFrame-1;
    clockFit = polyfit(frameNumber,observedDelaySamples,1);
    appliedDelaySamples = polyval(clockFit,frameNumber);
    drift.delayResidualStdSamples = std(observedDelaySamples-appliedDelaySamples);
    drift.delayCorrectionMode = 'linear-clock';
    if drift.delayResidualStdSamples>cfg.frameAlignmentMaxResidualStdSamples
        warning('Clock fit residual is %.4f samples.',drift.delayResidualStdSamples);
    end

    % Pass 2 applies the fitted clock correction.
    % Eq. (26) reconstructs the full-band range response by IDFT.
    % Eq. (50) applies the mask B_q[k] before the IDFT for each view.
    % Cache only corrected views so fusion can work in distance blocks.
    cachePath = [tempname(tempdir),'.bin'];
    [cacheFid,message] = fopen(cachePath,'w+b','ieee-le');
    if cacheFid < 0
        error('Cannot open frequency-view cache: %s',message);
    end
    cacheCleanup = onCleanup(@() ...
        cleanup_sample_cache_local(cacheFid,cachePath));
    timingMetric = zeros(1,nFrame);
    clockBins = ifftshift((-ref.Nfft/2:ref.Nfft/2-1).');
    for pp=1:nFrame
        clockH = reconstruct_one_frame_ofdm_local(y,frameStarts(pp),ref,cfg);
        clockH = clockH.*exp(1j*2*pi*clockBins*appliedDelaySamples(pp)/ref.Nfft);
        clockH = clockH*exp(-1j*affinePhaseRad(pp))/(affineAmplitude(pp)+eps);
        clockFull = ifft(clockH,ref.Nfft);
        timingMetric(pp) = channel_tail_metric_local(clockFull,ref);
        clockViews = complex(zeros(nDistance,numel(masks)));
        for kk=1:numel(masks)
            clockSub = ifft(clockH.*masks{kk}(:),ref.Nfft);
            clockViews(:,kk) = clockSub(channelRows);
        end
        clockPacked = [real(clockViews).';imag(clockViews).'];
        assert(fwrite(cacheFid,clockPacked,'double')==2*nDistance*numel(masks), ...
            'Incomplete linear-clock frequency-view cache write.');
    end

    A = noise_view_operator_local(ref,cfg,masks);
    noiseGram = A.'*conj(A);
    noiseGram = (noiseGram+noiseGram')/2;
    scale = real(trace(noiseGram))/size(noiseGram,1);
    assert(isfinite(scale)&&scale>realmin,'Noise Gram must have positive trace.');
    noiseGram = noiseGram/scale;
    measuredCovariance = phase_noise_finalize_local(noiseState,ref,cfg,A);
    phaseReliability = fuse_ofdm_frequency_cache_local(cacheFid,nDistance, ...
        numel(masks),nFrame,cfg,noiseGram,measuredCovariance,affineAmplitude);
end

function roi = select_spatial_processing_roi_local(ref,cfg)
    % The full FFT remains necessary for FDE and the synchronization metric.
    % Retain extra edge rows before fusion/phase; select final analysis after CH2 registration.
    requested = [cfg.localizationEdgeExcludeM, ...
        cfg.linkLengthM-cfg.localizationEdgeExcludeM];
    assert(all(isfinite(requested)) && requested(1)>=0 && requested(2)>requested(1), ...
        'The spatial processing range must be a nonempty part of the fiber.');
    raw = (0:ref.Mcell-1).'*ref.dz;
    calibrated = cfg.distanceScale*raw+cfg.distanceOffsetM;
    assert(cfg.distanceScale>0, 'Distance calibration must be increasing.');
    coreRows = find(calibrated>=requested(1) & calibrated<=requested(2));
    G = cfg.gaugeSamp;
    assert(numel(coreRows)>G && all(diff(coreRows)==1), ...
        'Spatial processing range must contain more than one complete gauge.');
    marginBins = double(cfg.preRegistrationMarginBins);
    assert(isscalar(marginBins)&&isfinite(marginBins)&&marginBins>=0&& ...
        marginBins==round(marginBins), ...
        'preRegistrationMarginBins must be a finite nonnegative integer.');
    rows = (max(1,coreRows(1)-marginBins): ...
        min(ref.Mcell,coreRows(end)+marginBins)).';
    z = calibrated(rows);
    roi = struct('channelOriginalRows',rows,'channelDistanceM',z, ...
        'gaugeOriginalLeftRows',rows(1:end-G), ...
        'gaugeDistanceM',(z(1:end-G)+z(1+G:end))/2);
end

function info = align_ofdm_frame_by_envelope_local(v,reference,validMask,ref,cfg)
    % Estimate the accumulated scope/AWG delay from the full Rayleigh
    % amplitude fingerprint, then refine it over a tightly bounded
    % fractional-sample interval. This avoids unwrapping a noisy random
    % channel phase across thousands of subcarriers.
    v = v(:);
    reference = reference(:);
    validMask = logical(validMask(:));
    N = numel(v);
    if numel(reference) ~= N || numel(validMask) ~= N
        error('OFDM envelope-alignment input sizes do not match.');
    end

    hNow = ifft(v,N);
    hRef = ifft(reference,N);
    ampNow = detrend(abs(hNow(1:ref.Mcell)));
    ampRef = detrend(abs(hRef(1:ref.Mcell)));

    maxLag = min(ref.Mcell-1,max(1, ...
        round(cfg.frameAlignmentMaxDelaySamples)));
    [corrAmp,lags] = xcorr(ampNow,ampRef,maxLag,'coeff');
    [~,idxLag] = max(real(corrAmp));
    integerDelay = lags(idxLag);

    vs = fftshift(v);
    rs = fftshift(reference);
    ms = fftshift(validMask);
    k = ((-N/2):(N/2-1)).';

    refAmp = abs(rs(ms));
    curAmp = abs(vs(ms));
    refFloor = cfg.frameAlignmentAmplitudeFloorRelative*median(refAmp);
    curFloor = cfg.frameAlignmentAmplitudeFloorRelative*median(curAmp);
    use = ms & isfinite(real(vs)) & isfinite(imag(vs)) & ...
        isfinite(real(rs)) & isfinite(imag(rs)) & ...
        abs(rs) >= refFloor & abs(vs) >= curFloor;
    if nnz(use) < cfg.frameAlignmentMinBins
        error('Only %d bins remain for constrained frame alignment.', ...
            nnz(use));
    end

    ratio = vs(use)./(rs(use)+eps);
    unitRatio = ratio./(abs(ratio)+eps);
    unitRatio = unitRatio.*exp(1j*2*pi*k(use)*integerDelay/N);
    weights = abs(vs(use)).*abs(rs(use));
    weights = weights/(median(weights)+eps);
    weights = min(weights,percentile_local(weights,90));

    nGrid = max(3,round(cfg.frameAlignmentFractionalGridPoints));
    span = abs(cfg.frameAlignmentFractionalSpanSamples);
    deltaGrid = linspace(-span,span,nGrid);
    persistent cacheN cacheSpan cacheGrid cacheExp
    if isempty(cacheExp) || isempty(cacheN) || cacheN ~= N || ...
            cacheSpan ~= span || cacheGrid ~= nGrid
        cacheN = N;
        cacheSpan = span;
        cacheGrid = nGrid;
        kAll = ((-N/2):(N/2-1)).';
        cacheExp = exp(1j*2*pi/N*(kAll*deltaGrid));
    end
    coherence = abs((weights.*unitRatio).' * cacheExp(use,:));
    [~,idxFractional] = max(coherence);
    fractionalDelay = deltaGrid(idxFractional);
    totalDelay = integerDelay+fractionalDelay;

    delayCorrection = exp(1j*2*pi*k*totalDelay/N);
    correctedShift = vs.*delayCorrection;
    correctedRatio = correctedShift(use)./(rs(use)+eps);
    commonPhase = angle(sum(weights.* ...
        correctedRatio./(abs(correctedRatio)+eps)));
    correctedShift = correctedShift*exp(-1j*commonPhase);
    amplitude = median(abs(correctedShift(use)./(rs(use)+eps)));
    info = struct('commonPhaseRad',commonPhase,'delaySamples',totalDelay,'amplitude',amplitude);
end

function H = reconstruct_one_frame_ofdm_local(y,startIdx,ref,cfg)
    % Removing the CP converts the linear model in Eq. (20) to the circular
    % model in Eq. (21). The FFT gives the frequency-domain model in Eqs. (22)-(23).
    useStart = startIdx+ref.Lcp;
    yUseful = y(useStart:useStart+ref.Nfft-1);
    Y = fft(yUseful,ref.Nfft);
    % Eq. (25) uses a regularized inverse on the active bins. X is the
    % transmit spectrum multiplied by the receiver's digital RF filter response.
    % DC and guard bins stay zero. Eq. (24) is the ideal ZF limit.
    active = ref.activeBinMask;
    X = ref.Xfde;
    xPow = abs(X).^2;
    lambda = cfg.fdeRegularizationRelative*max(xPow(active));
    H = complex(zeros(ref.Nfft,1));
    H(active) = Y(active).*conj(X(active))./(xPow(active)+lambda+eps);
end

function metric = channel_tail_metric_local(h,ref)
    mainE = sum(abs(h(1:ref.Mcell)).^2);
    tailE = sum(abs(h(ref.Mcell+1:end)).^2)+eps;
    metric = mainE/tailE;
end

function sums = circular_forward_sum_local(x,L)
    x = x(:);
    N = numel(x);
    L = min(N,max(1,round(L)));
    x2 = [x;x];
    cs = [0;cumsum(x2)];
    starts = (1:N).';
    sums = cs(starts+L)-cs(starts);
end

function [sos,g] = rf_sos_local(cfg)
    Wn = cfg.rxRfBpfHalfPowerHz / (cfg.FsScope/2);
    if Wn(1) <= 0 || Wn(2) >= 1 || Wn(1) >= Wn(2)
        error('Invalid RF bandpass frequency setting.');
    end

    [z, p, k] = butter(cfg.rxRfBpfOrder, Wn, 'bandpass');
    [sos, g] = zp2sos(z, p, k);
end

function filter_scope_blocks_local(fid,n,sos,g)
    % R2021b SOS filtfilt reflects the record ends for each section. Carry
    % the filter state across blocks in each direction (no internal edges).
    sos(1,1:3) = g*sos(1,1:3);
    edge = max(1,3*filtord(sos));
    blockSize = 65536;
    for section = 1:size(sos,1)
        b = sos(section,1:3).'/sos(section,4);
        a = sos(section,4:6).'/sos(section,4);
        zi = (eye(2)-[-a(2:3),[1;0]]) \ (b(2:3)-b(1)*a(2:3));
        head = read_rf_block_local(fid,0,edge+1);
        tail = read_rf_block_local(fid,n-edge-1,edge+1);
        left = 2*head(1)-head(end:-1:2);
        right = 2*tail(end)-tail(end-1:-1:1);
        [~,state] = filter(b,a,left,zi*left(1));
        for first = 1:blockSize:n
            count = min(blockSize,n-first+1);
            [block,state] = filter(b,a,read_rf_block_local(fid,first-1,count),state);
            write_rf_block_local(fid,first-1,block);
        end
        tail = filter(b,a,right,state);
        [~,state] = filter(b,a,flipud(tail),zi*tail(end));
        for last = n:-blockSize:1
            count = min(last,blockSize);
            block = read_rf_block_local(fid,last-count,count);
            [block,state] = filter(b,a,flipud(block),state);
            write_rf_block_local(fid,last-count,flipud(block));
        end
    end
end

function out = mix_resample_scope_blocks_local(fid,n,mixRate,p,q)
    % Start on the original rational sampling grid. The overlaps supply the
    % entire FIR on both sides; resample supplies the true record-end padding.
    blockSize = 65536;
    total = 0;
    for start0 = 0:blockSize:n-1
        idx0 = (start0:min(start0+blockSize,n)-1).';
        rf = read_rf_block_local(fid,start0,numel(idx0));
        total = total + sum(rf.*exp(mixRate*idx0));
    end
    offset = total/n;
    [~,h] = resample(zeros(2,1),p,q);
    overlap = q*ceil((numel(h)-1)/(2*p*q));
    stride = q*max(1,floor(blockSize/q));
    out = complex(zeros(ceil(n*p/q),1));
    for start0 = 0:stride:n-1
        stop0 = min(start0+stride,n);
        input0 = max(0,start0-overlap);
        inputEnd = min(n,stop0+overlap);
        idx0 = (input0:inputEnd-1).';
        mix = read_rf_block_local(fid,input0,numel(idx0)).*exp(mixRate*idx0);
        block = resample(mix-offset,p,q,h);
        out0 = start0*p/q;
        count = ceil(stop0*p/q)-out0;
        skip = (start0-input0)*p/q;
        out(out0+(1:count)) = block(skip+(1:count));
    end
end

function block = read_rf_block_local(fid,start0,count)
    assert(fseek(fid,8*start0,'bof')==0,'Cannot seek in the RF sample cache.');
    block = fread(fid,count,'*double');
    assert(numel(block)==count,'Incomplete RF sample cache read.');
end


function write_rf_block_local(fid,start0,block)
    assert(fseek(fid,8*start0,'bof')==0,'Cannot seek in the RF sample cache.');
    assert(fwrite(fid,block,'double')==numel(block),'Incomplete RF cache write. Check temporary disk space.');
end


function normalize_rf_cache_local(fid,n)
    blockSize = 65536;
    total = 0;
    for first = 0:blockSize:n-1
        total = total+sum(read_rf_block_local(fid,first,min(blockSize,n-first)));
    end
    dc = total/n;
    sumSquares = 0;
    for first = 0:blockSize:n-1
        v = read_rf_block_local(fid,first,min(blockSize,n-first))-dc;
        sumSquares = sumSquares+sum(v.^2);
    end
    scale = sqrt(sumSquares/n)+eps;
    for first = 0:blockSize:n-1
        v = read_rf_block_local(fid,first,min(blockSize,n-first));
        write_rf_block_local(fid,first,(v-dc)/scale);
    end
end

function [x, meta] = read_scope_csv_column_fast_local(filename, rxColumn, maxSamples,rfFid)
    if nargin<4,rfFid=[];end
    if isempty(rxColumn) || rxColumn < 1 || rxColumn ~= round(rxColumn)
        error('rxColumn must be a positive integer for fast single-column reading.');
    end

    fid = fopen(filename, 'r');
    if fid < 0
        error('Cannot open %s.', filename);
    end
    cleaner = onCleanup(@() fclose(fid)); %#ok<NASGU>

    firstLine = fgetl(fid);
    meta = struct('t0', NaN, 'tInc', NaN, 'firstLine', string(firstLine), ...
        'firstLineIsData', false, 'headerLinesSkipped', 1);
    if ischar(firstLine)
        tokens = strtrim(strsplit(strtrim(firstLine), ','));
        values = str2double(tokens);
        numericTokens = ~isnan(values) | strcmpi(tokens,'NaN');
        if numel(tokens)>=rxColumn && all(numericTokens)
            frewind(fid); % Headerless scope data: retain the first ADC sample.
            meta.firstLineIsData = true;
            meta.headerLinesSkipped = 0;
        end
    end

    if ischar(firstLine)
        tok = regexp(firstLine, 't0\s*=\s*([+-]?\d*\.?\d+(?:[eE][+-]?\d+)?)', ...
            'tokens', 'once');
        if ~isempty(tok)
            meta.t0 = str2double(tok{1});
        end
        tok = regexp(firstLine, 'tInc\s*=\s*([+-]?\d*\.?\d+(?:[eE][+-]?\d+)?)', ...
            'tokens', 'once');
        if ~isempty(tok)
            meta.tInc = str2double(tok{1});
        end
    end

    fmt = [repmat('%*f', 1, rxColumn-1), '%f%*[^\n]'];
    [x,meta.numericRowsRead,meta.nonfiniteRowsDiscarded] = ...
        read_numeric_column_blocks_local(fid,fmt,maxSamples,rfFid);
    if isempty(rfFid) && meta.nonfiniteRowsDiscarded
        x = x(isfinite(x));
    end

    if meta.numericRowsRead==meta.nonfiniteRowsDiscarded
        error('Selected column contains no finite numeric samples.');
    end
end

function [x,count,discarded] = read_numeric_column_blocks_local(fid,fmt,maxSamples,rfFid)
    if nargin<4,rfFid=[];end
    % For a complete capture, count line endings first so that textscan
    % needs space for only a small batch in addition to the output vector.
    if ~isempty(rfFid)
        capacity = 0;
    elseif isinf(maxSamples)
        start = ftell(fid);
        capacity = 1;
        while ~feof(fid)
            bytes = fread(fid,4*1024*1024,'*uint8');
            capacity = capacity+nnz(bytes==10);
        end
        assert(fseek(fid,start,'bof')==0,'Cannot rewind scope CSV data.');
    else
        capacity = min(floor(maxSamples),2000000);
    end
    x = zeros(capacity,1);
    count = 0;
    discarded = 0;
    carry = uint8([]);
    while count<maxSamples
        bytes = fread(fid,1024*1024,'*uint8');
        if isempty(bytes) && isempty(carry),break;end
        buffer = [carry(:); bytes];
        if feof(fid)
            last = numel(buffer);
        else
            last = find(buffer==10,1,'last');
            if isempty(last),carry = buffer;continue;end
        end
        carry = buffer(last+1:end);
        data = char(buffer(1:last).');
        if isinf(maxSamples)
            block = textscan(data,fmt,'Delimiter',',','CollectOutput',true);
        else
            block = textscan(data,fmt,maxSamples-count,'Delimiter',',','CollectOutput',true);
        end
        n = numel(block{1});
        valid = isfinite(block{1});
        if isempty(rfFid)
            x(count+(1:n),1) = block{1};
        elseif any(valid)
            write_rf_block_local(rfFid,count-discarded,block{1}(valid));
        end
        discarded = discarded+nnz(~valid);
        count = count+n;
        if feof(fid),break;end
    end
    if isempty(rfFid),x(count+1:end) = [];end
end

function [fBest,info] = estimate_waveform_frequency_local(x,t,Fs,bandHz,F,mag)
    % Seed from the final trace amplitude spectrum over the same full band.
    % A continuous-frequency least-squares fit removes FFT-bin bias and the
    % frequency-dependent spatial-whitening bias. No samples are replaced.
    x = double(x(:)); t = double(t(:));
    assert(numel(t)==numel(x));
    if ~all(isfinite(x)&isfinite(t))
        ix = waveform_longest_finite_run_local(isfinite(x)&isfinite(t));
        x=x(ix);t=t(ix);
        [F,mag] = one_sided_spectrum_local(x,Fs);
    end
    assert(numel(x)>=4 && all(isfinite(x)) && all(isfinite(t)));
    use = F>0 & F>=bandHz(1) & F<=bandHz(2) & isfinite(mag);
    assert(any(use), 'No positive-frequency waveform spectrum is available.');
    fBand = F(use); magBand = mag(use);
    [~,iPeak] = max(magBand);
    fPeak = fBand(iPeak);
    resolutionHz = Fs/numel(x);
    % Zero is excluded only from the sin/cos fit: its DC term is separate.
    limits = [max([bandHz(1),resolutionHz*1e-3,fPeak-resolutionHz]), ...
        min(bandHz(2),fPeak+resolutionHz)];
    assert(limits(2)>limits(1), 'Empty waveform frequency-fit interval.');
    tc = t-mean(t);
    gridHz = unique([linspace(limits(1),limits(2),17),fPeak]);
    rss = zeros(size(gridHz));
    for k = 1:numel(gridHz)
        rss(k) = waveform_tone_residual_local(x,tc,gridHz(k));
    end
    [bestResidual,iBest] = min(rss);
    fBest = gridHz(iBest);
    lo = gridHz(max(1,iBest-1)); hi = gridHz(min(numel(gridHz),iBest+1));
    if hi>lo
        [fTry,rTry] = fminbnd(@(f)waveform_tone_residual_local(x,tc,f), ...
            lo,hi,optimset('TolX',1e-7,'Display','off'));
        if isfinite(rTry) && rTry<bestResidual
            fBest = fTry; bestResidual = rTry;
        end
    end
    assert(isfinite(bestResidual), 'No well-conditioned waveform tone fit.');
    A = [sin(2*pi*fBest*tc),cos(2*pi*fBest*tc),ones(numel(tc),1)];
    info = struct('method','final_trace_spectrum_then_continuous_least_squares', ...
        'spectralPeakHz',fPeak,'selectedFrequencyHz',fBest, ...
        'searchRangeHz',limits,'residualSumSquares',bestResidual, ...
        'designReciprocalCondition',rcond(A.'*A), ...
        'cyclesObserved',fBest*(t(end)-t(1)), ...
        'nearSearchBoundary',min(abs(fBest-limits))<resolutionHz*1e-3);
end

function residual = waveform_tone_residual_local(x,t,f)
    A = [sin(2*pi*f*t),cos(2*pi*f*t),ones(numel(t),1)];
    if rcond(A.'*A)<1e-12
        residual = Inf;
    else
        e = x-A*(A\x);
        residual = sum(e.^2);
    end
end

function [F,mag] = one_sided_spectrum_local(x,Fs)
    x = x(:);
    assert(numel(x)>=4,'Spectrum requires at least four continuous finite frames.');
    x = x - mean(x);
    P = numel(x);
    Nfft = 2^nextpow2(max(1024, 8*P));
    win = hann(P);
    X = fft(x .* win, Nfft);
    F = (0:Nfft/2-1).' * Fs / Nfft;
    mag = abs(X(1:Nfft/2));
    mag = mag(:);
end

function c = corr_local(x, y)
    x = x(:);
    y = y(:);
    valid = isfinite(x) & isfinite(y);
    x = x(valid);
    y = y(valid);
    if numel(x) < 2
        c = NaN;
        return;
    end
    x = x - mean(x);
    y = y - mean(y);
    c = real((x' * y) / (norm(x) * norm(y) + eps));
end

function q = percentile_local(x, p)
    x = x(:);
    x = x(isfinite(x));

    if isempty(x)
        q = NaN;
        return;
    end

    x = sort(x, 'ascend');
    if isscalar(x)
        q = x;
        return;
    end

    pos = 1 + (p/100)*(numel(x)-1);
    lo = floor(pos);
    hi = ceil(pos);

    if lo == hi
        q = x(lo);
    else
        q = x(lo) + (pos-lo)*(x(hi)-x(lo));
    end
end

function [p,q] = bounded_resample_ratio_local( ...
        FsOut,FsIn,tolerancePpm)
    ratio = FsOut/FsIn;
    tolerance = max(16*eps(ratio), ...
        abs(ratio)*max(tolerancePpm,0)*1e-6);
    [p,q] = rat(ratio,tolerance);
    if double(p)*double(q) >= 2^31
        error(['No bounded rational resampling ratio was found. ', ...
            'FsOut/FsIn = %.15g, P/Q = %d/%d.'],ratio,p,q);
    end
end

function A = noise_view_operator_local(ref,cfg,masks)
    % The linear frequency operator is shared by the whitening Gram and
    % the propagation of the measured quiet-tail noise into gauge endpoints.
    active = logical(ref.activeBinMask(:));
    X = ref.Xfde(:);
    xPow = abs(X).^2;
    lambda = cfg.fdeRegularizationRelative*max(xPow(active));
    operator = complex(zeros(ref.Nfft,1));
    operator(active) = conj(X(active))./(xPow(active)+lambda+eps);
    A = complex(zeros(ref.Nfft,numel(masks)));
    for kk = 1:numel(masks)
        A(:,kk) = masks{kk}(:).*operator;
    end
end

function phaseReliability = fuse_ofdm_frequency_cache_local( ...
        fid,nDistance,nView,nFrame,cfg,noiseGram,measuredCovariance,frameAmplitude)
    gaugeSamp = cfg.gaugeSamp;
    assert(cfg.fusionBinBatch>=1&&isfinite(cfg.fusionBinBatch)&& ...
        cfg.fusionBinBatch==round(cfg.fusionBinBatch));
    nGauge = nDistance-gaugeSamp;
    phaseReliability.phaseRaw = nan(nGauge,nFrame,'single');
    phaseReliability.observationReliable = false(nGauge,nFrame);
    % Retain only the previous gaugeSamp fused channels. This avoids
    % recalibrating overlap rows and avoids a full nDistance x nFrame map.
    carry = complex(zeros(0,nFrame));
    carryVariance = zeros(0,nFrame);
    for lo = 1:cfg.fusionBinBatch:nDistance
        rows = lo:min(lo+cfg.fusionBinBatch-1,nDistance);
        H = complex(zeros(numel(rows),nView,nFrame));
        for pp = 1:nFrame
            offset = 16*nView*((pp-1)*nDistance+lo-1);
            assert(fseek(fid,offset,'bof')==0, ...
                'Cannot seek frequency-view cache.');
            [packed,count] = fread(fid,[2*nView,numel(rows)],'double=>double');
            assert(count==2*nView*numel(rows), ...
                'Incomplete frequency-view cache read.');
            H(:,:,pp) = complex(packed(1:nView,:).', ...
                packed(nView+1:end,:).');
        end
        [C,coefficients,valid] = fixed_frequency_channel_segment(H,noiseGram,cfg.frequencyNoiseRidgeRelative);
        variance = real(sum((coefficients*measuredCovariance).*conj(coefficients),2));
        assert(all(isfinite(variance(valid)) & variance(valid)>=0), ...
            'Invalid propagated absolute complex noise variance.');
        joined = [carry;C];
        joinedVariance = [carryVariance;variance./max(frameAmplitude.^2,realmin)];
        joinedFirst = lo-size(carry,1);
        rightRows = rows(rows>gaugeSamp);
        if ~isempty(rightRows)
            rightLocal = rightRows-joinedFirst+1;
            leftLocal = rightLocal-gaugeSamp;
            [phase,observation] = phase_reliable_gauge_local( ...
                joined,leftLocal,rightLocal,joinedVariance,cfg);
            gaugeRows = rightRows-gaugeSamp;
            phaseReliability.phaseRaw(gaugeRows,:) = single(phase);
            phaseReliability.observationReliable(gaugeRows,:) = observation;
        end
        keep = min(gaugeSamp,size(joined,1));
        carry = joined(end-keep+1:end,:);
        carryVariance = joinedVariance(end-keep+1:end,:);
        if lo==1||rows(end)==nDistance||mod(lo-1,10*cfg.fusionBinBatch)==0
            fprintf('Fixed frequency calibration: %d / %d distance rows.\n', ...
                rows(end),nDistance);
        end
    end
end

function cleanup_sample_cache_local(fid,path)
    % Cleanup is deliberately non-throwing so it cannot hide a DSP error.
    try
        if ~isempty(fid),fclose(fid);end
    catch
    end
    if ~isempty(path)&&isfile(path)
        try
            delete(path);
        catch
            warning('Temporary sample cache could not be deleted: %s',path);
        end
    end
end

function [channel,coefficients,calibrationValid] = fixed_frequency_channel_segment(H,noiseShape,ridge)
% For Eq. (27), estimate one complex coefficient
% per view and distance from the uncentered covariance in whitened
% coordinates. Hold those coefficients fixed across all acquisition frames.
[nr,nv,nt] = size(H);
H = double(H);
channel = complex(nan(nr,nt));
assert(isequal(size(noiseShape),[nv nv])&&all(isfinite(noiseShape),'all'), ...
    'noiseCovariance must be a finite [view,view] Hermitian covariance.');
assert(norm(noiseShape-noiseShape','fro')<=1e-10*max(norm(noiseShape,'fro'),realmin), ...
    'noiseCovariance is not Hermitian in E[n_v*conj(n_w)] coordinates.');
noiseShape=(noiseShape+noiseShape')/2;noiseScale=real(trace(noiseShape))/nv;
assert(isfinite(noiseScale)&&noiseScale>realmin,'Noise covariance must have positive trace.');
noiseShape=noiseShape/noiseScale;lambda=real(eig(noiseShape));
assert(min(lambda)>=-1e-10*max(max(lambda),1),'Noise covariance must be positive semidefinite.');
assert(isscalar(ridge)&&isfinite(ridge)&&ridge>0,'noiseRidgeRelative must be positive.');
noiseFactor = chol(noiseShape+ridge*eye(nv),'lower');
coefficients = complex(zeros(nr,nv));
calibrationValid = false(nr,1);
for r = 1:nr
    block = reshape(H(r,:,:),nv,nt);
    [v,valid] = calibrate_vector_local(block,noiseFactor);
    if ~valid,continue;end
    calibrationValid(r) = true;
    matched = noiseFactor'\v;
    c = conj(matched)/sum(abs(matched));
    coefficients(r,:) = c.';
    valid=isfinite(block);safe=block;safe(~valid)=0;
    used=abs(c)>0;weighted=c.*safe;
    value=sum(weighted,1);
    outputValid=all(valid|~used,1)&isfinite(value);
    % Strict fixed-combiner policy: a missing used view invalidates the
    % output frame; do not silently change the estimator/phase calibration.
    value(~outputValid)=complex(NaN,NaN);channel(r,:)=value;
end
end

function [vector,valid] = calibrate_vector_local(block,noiseFactor)
nv=size(block,1);finite=isfinite(block);safe=block;safe(~finite)=0;
counts = double(finite)*double(finite).';
inputScale=max(abs(safe),[],'all');
vector=complex(zeros(nv,1));
valid = false;
if ~isfinite(inputScale)||inputScale<=realmin,return;end
safe=safe/inputScale;covariance=(safe*safe')./max(counts,1);
covariance=(covariance+covariance')/2;
if ~all(isfinite(covariance),'all'),return;end
covariance=(noiseFactor\covariance)/noiseFactor';
covariance=(covariance+covariance')/2;
[V,L]=eig(covariance,'vector');L=real(L);
positive=max(L,0);[largest,index]=max(positive);
if ~isfinite(largest)||largest<=realmin,return;end
% Eigenvectors are unchanged by clipping negative covariance eigenvalues.
vector=V(:,index);[~,anchor]=max(abs(vector));
vector=vector*exp(-1j*angle(vector(anchor)));vector=vector/norm(vector);
valid = true;
end

function phase = preprocess_phase_local(raw,t,breaks,cfg,fs)
% Filter and detrend each gauge within its own uninterrupted slow-time runs.
assert(numel(t)==size(raw,2)&&numel(breaks)==numel(t)&&all(diff(t)>0));
dt = diff(t); continuous = ~breaks(2:end);
assert(all(abs(dt(continuous)*fs-1)<1e-3),'Continuous frames must follow the probing-period grid.');
phase = double(raw);
[b,a] = butter(cfg.phaseFilterOrder,cfg.phaseBand_Hz(2)/(fs/2),'low');
minLength = 3*(max(numel(a),numel(b))-1);
filtered = nan(size(phase));
full = all(isfinite(phase),2)&~any(breaks(2:end));
if any(full)&&size(phase,2)>minLength
    filtered(full,:) = filtfilt(b,a,phase(full,:).').';
end
for row = find(~full).'
    segments = finite_segments_local(isfinite(phase(row,:)).',breaks);
    for j = 1:size(segments,1)
        ix = segments(j,1):segments(j,2);
        if numel(ix)>minLength, filtered(row,ix) = filtfilt(b,a,phase(row,ix)); end
    end
end
assert(any(isfinite(filtered),'all'), ...
    'No segment is long enough for lowpass: need at least %d continuous valid frames.',minLength+1);
full = all(isfinite(filtered),2)&~any(breaks(2:end));
if any(full)
    filtered(full,:) = detrend_time_segment_local(filtered(full,:),t);
end
for row = find(~full).'
    segments = finite_segments_local(isfinite(filtered(row,:)).',breaks);
    for j = 1:size(segments,1)
        ix = segments(j,1):segments(j,2);
        filtered(row,ix) = detrend_time_segment_local(filtered(row,ix),t(ix));
    end
end
phase = single(filtered);
end

function y = detrend_time_segment_local(y,t)
% Least-squares straight line for EACH ROW versus actual slow-time timestamps.
% Centering t improves conditioning and makes the intercept the row mean.
t = double(t(:).'); t = t-mean(t);
y = double(y); y = y-mean(y,2);
denominator = sum(t.^2);
if denominator>0
    slope = (y*t.')/denominator;
    y = y-slope*t;
end
end

function segments=finite_segments_local(valid,breakBefore)
valid=valid(:);breakBefore=breakBefore(:);assert(numel(valid)==numel(breakBefore));
first=find(valid & ([true;~valid(1:end-1)] | breakBefore));
last=find(valid & ([~valid(2:end);true] | [breakBefore(2:end);true]));
assert(numel(first)==numel(last));segments=[first last];
end

function phase = remove_phase_dc_local(phase,t,breaks)
% Remove the temporal mean of each distance bin and finite continuous run.
assert(numel(t)==size(phase,2)&&numel(breaks)==numel(t)&&breaks(1));
first=find(breaks(:));last=[first(2:end)-1;size(phase,2)];
for si=1:numel(first)
    a=first(si);b=last(si);block=double(phase(:,a:b));
    full=all(isfinite(block),2);mu=mean(block(full,:),2);
    phase(full,a:b)=cast(block(full,:)-mu,'like',phase);
    for row=find(~full).'
        finite=isfinite(block(row,:));
        starts=find(finite&[true ~finite(1:end-1)]);
        stops=find(finite&[~finite(2:end) true]);
        for ri=1:numel(starts)
            ix=starts(ri):stops(ri);m=mean(block(row,ix));
            phase(row,a-1+ix)=cast(block(row,ix)-m,'like',phase);
        end
    end
end
end

function state = phase_noise_initialize_local(ref,cfg)
% Observe input noise only after the entire physical-fibre response.
startTime=ref.fullResponseLen/cfg.FsBB+cfg.phaseNoiseQuietGuard_s;
endTime=ref.NrepBase/cfg.FsBB-cfg.phaseNoiseQuietGuard_s;
time=(0:ref.NrepBase-1)'/cfg.FsBB;
indices=find(time>=startTime & time<=endTime);
L=cfg.phaseNoiseFftLength;
assert(isscalar(L)&&L>=16&&L==round(L)&&mod(L,2)==0);
assert(numel(indices)>=L, ...
 'Observed quiet tail has %d samples; %d required. Check full fibre response, PRI and noise guard.',numel(indices),L);
window=.5-.5*cos(2*pi*(0:L-1)'/L);
state=struct('indices',indices,'window',window,'fftLength',L,'powerSum',zeros(L,1), ...
 'windowCount',0);
end

function state = phase_noise_update_local(state,y,startIndex)
indices=startIndex-1+state.indices;
indices=indices(indices>=1 & indices<=numel(y));
quiet=double(y(indices));L=state.fftLength;
for first=1:L/2:numel(quiet)-L+1
 block=quiet(first:first+L-1);
 if ~all(isfinite(block)),continue;end
 spectrum=fft(block.*state.window,L);
 state.powerSum=state.powerSum+abs(spectrum).^2/sum(state.window.^2);
 state.windowCount=state.windowCount+1;
end
end

function covariance = phase_noise_finalize_local(state,ref,cfg,A)
assert(state.windowCount>=8,'At least 8 observed quiet-tail Welch windows are required.');
L=state.fftLength;power=state.powerSum/state.windowCount;
f=(-L/2:L/2-1)'*cfg.FsBB/L;
shifted=fftshift(power);f=[f;cfg.FsBB/2];shifted=[shifted;shifted(1)];
N=ref.Nfft;
decoderFrequency=ifftshift((-N/2:N/2-1)'*cfg.FsBB/N);
Py=interp1(f,shifted,decoderFrequency,'linear');
assert(all(isfinite(Py)&Py>=0)&&any(Py>0),'Invalid observed noise spectrum.');
covariance=(A.'*(Py.*conj(A)))/ref.Nfft;
covariance=(covariance+covariance')/2;
end


function [phase,observation] = phase_reliable_gauge_local(C,left,right,variance,cfg)
% Take the phase of the gauge product in Eq. (28), formed by multiplying
% the far endpoint by the conjugate of the near endpoint. Normalization
% leaves this angle unchanged. Sec. V accepts both endpoints at >=2 noise
% RMS and rejects a phase step whose three-sigma margin reaches pi.
assert(isnumeric(C)&&ismatrix(C),'C must be a numeric row-by-frame matrix.');
[nChannel,nFrame] = size(C);
assert(isnumeric(variance)&&ismatrix(variance)&&isreal(variance)&& ...
    size(variance,1)==nChannel&& ...
    (size(variance,2)==1||size(variance,2)==nFrame), ...
    'variance must be [distance row,1] or [distance row,slow-time frame].');
assert(isnumeric(left)&&isnumeric(right)&&numel(left)==numel(right)&& ...
    all(isfinite(left(:)))&&all(isfinite(right(:)))&& ...
    all(left(:)==round(left(:)))&&all(right(:)==round(right(:)))&& ...
    all(left(:)>=1&left(:)<=nChannel)&&all(right(:)>=1&right(:)<=nChannel), ...
    'Endpoint indices must be paired valid integer distance-row indices.');
assert(isfield(cfg,'phaseMinEndpointNoiseRatio')&& ...
    isscalar(cfg.phaseMinEndpointNoiseRatio)&& ...
    isfinite(cfg.phaseMinEndpointNoiseRatio)&&cfg.phaseMinEndpointNoiseRatio>1);
assert(isfield(cfg,'phaseTransitionGuardSigma')&& ...
    isscalar(cfg.phaseTransitionGuardSigma)&& ...
    isfinite(cfg.phaseTransitionGuardSigma)&&cfg.phaseTransitionGuardSigma>=0);
left = left(:); right = right(:);
al = abs(C(left,:)); ar = abs(C(right,:));
vl = real(variance(left,:)); vr = real(variance(right,:));
sl = sqrt(max(vl,realmin)); sr = sqrt(max(vr,realmin));
finite = isfinite(C(left,:))&isfinite(C(right,:))& ...
    isfinite(al)&isfinite(ar)&al>realmin&ar>realmin& ...
    isfinite(vl)&isfinite(vr)&vl>0&vr>0;
ratio = min(al./sl,ar./sr);
observation = finite&ratio>=cfg.phaseMinEndpointNoiseRatio;
unit = (C(right,:)./max(ar,realmin)).*conj(C(left,:)./max(al,realmin));
unit(~finite) = complex(NaN,NaN);
% Conservative endpoint-covariance bound (Sec. V). Temporal noise
% independence between adjacent frames is an approximation.
stdBound = (sl./max(al,realmin)+sr./max(ar,realmin))/sqrt(2);
stdBound(~finite) = NaN;
rejected = false(size(observation));
if cfg.phaseTransitionGuardSigma>0&&nFrame>1
    delta = angle(unit(:,2:end).*conj(unit(:,1:end-1)));
    margin = cfg.phaseTransitionGuardSigma* ...
        hypot(stdBound(:,2:end),stdBound(:,1:end-1));
    rejected(:,2:end) = observation(:,2:end)&observation(:,1:end-1)& ...
        abs(delta)+margin>=pi;
end
keep = observation&~rejected;
% In Eq. (29), each uninterrupted reliable run
% has its own first-sample phase reference. Gaps remain NaN.
phase = nan(numel(left),nFrame);
for row = 1:numel(left)
    starts = find(keep(row,:)&[true ~keep(row,1:end-1)]);
    stops = find(keep(row,:)&[~keep(row,2:end) true]);
    for k = 1:numel(starts)
        ix = starts(k):stops(k);
        value = unwrap(angle(unit(row,ix)));
        phase(row,ix) = value-value(1);
    end
end
end

function [masks,info] = make_frequency_bank_local(ref,cfg)
% Sec. V, Eq. (50): B_0 covers the active bins. Eight Hann windows span
% half the occupied bandwidth each and their starts are B_occ/14 apart.
N=double(ref.Nfft); B=double(ref.occupiedBandwidthHz); Fs=double(cfg.FsBB);
assert(isscalar(N)&&isfinite(N)&&N>=2&&N==round(N)&&mod(N,2)==0);
assert(isscalar(B)&&isfinite(B)&&B>0&&B<=Fs);
active=logical(ref.activeBinMask(:));
assert(numel(active)==N&&any(active));
nv = 8;
support = 0.5;
shift = (1-support)/(nv-1);
starts = (0:nv-1)'*shift;
stops = starts+support;
f=ifftshift((-N/2:N/2-1)'*Fs/N);u=f/B+.5;
masks = cell(1,1+nv);
masks{1} = double(active);
for k=1:nv
    mask = zeros(N,1);
    use = u>=starts(k) & u<stops(k) & active;
    mask(use) = .5*(1-cos(2*pi*(u(use)-starts(k))/support));
    masks{k+1} = mask;
end
info = struct('selectedMethod','FB_REPLICA_WDVS','selectedCount',1+nv, ...
    'selectedNames',["FULL";compose("OVERLAP_%d",(1:nv)')]);
end

function ix = waveform_longest_finite_run_local(finite)
    % Earliest longest contiguous finite support; missing intervals are never joined.
    finite=logical(finite(:).');
    starts=find(finite&[true ~finite(1:end-1)]);
    stops=find(finite&[~finite(2:end) true]);
    if isempty(starts),ix=[];return;end
    [~,best]=max(stops-starts+1);
    ix=starts(best):stops(best);
end

function stats = phase_energy_statistics_figure13_local(phase,zGauge,cfg,region,registeredBinIds0)
% Sec. V, manuscript Figs. 9(a) and 10(a): VRMS and BRMS are RMS phase
% over valid window and background observations. VBR in dB is
% 20*log10(VRMS/BRMS), equivalently 10*log10 of the energy ratio.
    z = double(zGauge(:));
    assert(size(phase,1)==numel(z), ...
        'Phase-energy statistics: phase and distance dimensions disagree.');
    ids = double(registeredBinIds0(:));
    assert(numel(ids)==numel(z)&&all(isfinite(ids))&& ...
        all(ids==round(ids))&&all(diff(ids)==1), ...
        'Phase-energy statistics require contiguous registered integer bin IDs.');
    searchRange = double(cfg.phaseEnergySearchBinRange0(:).');
    targetWidth = double(cfg.phaseEnergyWindowM);
    assert(numel(searchRange)==2 && all(isfinite(searchRange)) && ...
        all(searchRange==round(searchRange)) && searchRange(2)>searchRange(1) && ...
        isscalar(targetWidth) && isfinite(targetWidth) && targetWidth>0, ...
        'Phase-energy statistics require increasing integer bin bounds and positive window width.');
    stats = struct('available',false,'reason','no eligible window', ...
        'source','phaseMap before plot-only spatial smoothing', ...
        'selectionMethod','maximum valid-observation mean-square phase in a contiguous integer-bin window', ...
        'selectionUsesSameData',true,'isCalibratedSnr',false, ...
        'searchBinRange0',searchRange, ...
        'searchBinIndexConvention','zero-based CH2-registered common gauge-left bin IDs', ...
        'searchRangeM',[NaN NaN],'targetWindowWidthM',targetWidth, ...
        'nFrames',size(phase,2), ...
        'missingPolicy','finite squared-phase sum / finite observation count; phase NaNs unchanged', ...
        'energyUnit','rad^2','rmsUnit','rad','contrastUnit','dB', ...
        'vibrationEnergyRad2',NaN,'backgroundEnergyRad2',NaN, ...
        'vibrationRmsRad',NaN,'backgroundRmsRad',NaN,'energyContrastDb',NaN);
    if numel(z)<2 || isempty(phase)
        stats.reason = 'not enough distance bins or frames'; return;
    end
    step = median(diff(z));
    assert(isfinite(step) && step>0 && all(diff(z)>0), ...
        'Phase-energy statistics require an increasing distance grid.');
    assert(max(abs(diff(z)-step))<=max(1e-9,1e-6*step), ...
        'Phase-energy statistics require a uniform distance grid.');
    % Derived distance metadata only; selection below uses registered IDs.
    stats.searchRangeM = z(1)+(searchRange-ids(1))*step+[-step/2,step/2];
    % Bin cells, rather than only their centre-to-centre span, define width.
    nWindow = double(cfg.phaseEnergyWindowBins);
    assert(isscalar(nWindow) && isfinite(nWindow) && nWindow>=1 && ...
        nWindow==round(nWindow),'phaseEnergyWindowBins must be a positive integer.');
    stats.binSpacingM = step;
    stats.nWindowBins = nWindow;
    stats.windowWidthM = nWindow*step;
    if nWindow>numel(z)
        stats.reason = 'requested window exceeds the available distance grid'; return;
    end
    finite = isfinite(phase);
    rowCount = sum(finite,2);
    % Physical interior defines the coverage grid, including fully missing
    % rows. The energy denominator counts finite observations within it.
    eligible = isfinite(z) & z>=cfg.localizationEdgeExcludeM & ...
        z<=cfg.linkLengthM-cfg.localizationEdgeExcludeM;
    assert(numel(region.gaugeMask)==numel(z),'Common-region mask size mismatch.');
    eligible=eligible & region.gaugeMask;
    stats.comparisonGaugeCount=region.gaugeCount;
    stats.comparisonGaugeCenterRangeM=region.gaugeCenterRangeM;
    stats.comparisonLeftBinRange0=region.retainedLeftBinRange0;
    stats.comparisonEdgeGuardBins=region.edgeGuardBins;
    stats.comparisonEdgeGuardM=region.actualEdgeGuardM;
    squared = abs(double(phase)).^2;
    squared(~finite) = 0; % Summation only; the input phase and gaps stay intact.
    rowSum = sum(squared,2);
    kernel = ones(nWindow,1);
    windowSum = conv(rowSum,kernel,'valid');
    windowCount = conv(double(rowCount),kernel,'valid');
    first = (1:numel(z)-nWindow+1).'; last = first+nWindow-1;
    allowed = conv(double(eligible),kernel,'valid')==nWindow & ...
        ids(first)>=searchRange(1) & ids(last)<=searchRange(2) & windowCount>0;
    if ~any(allowed)
        stats.reason = 'no contiguous valid window fits wholly inside the search range'; return;
    end
    score = -inf(size(windowSum));
    score(allowed) = windowSum(allowed)./windowCount(allowed);
    [~,best] = max(score); % Earliest distance wins an exact tie.
    vibrationMask = false(size(z));
    vibrationMask(best:best+nWindow-1) = true;
    backgroundMask = eligible & ~vibrationMask;
    vCount = sum(rowCount(vibrationMask)); bCount = sum(rowCount(backgroundMask));
    vSum = sum(rowSum(vibrationMask)); bSum = sum(rowSum(backgroundMask));
    vPossible = nWindow*stats.nFrames;
    bPossible = nnz(backgroundMask)*stats.nFrames;
    vEnergy = vSum/vCount;
    if bCount>0, bEnergy = bSum/bCount; else, bEnergy = NaN; end
    if isfinite(bEnergy) && bEnergy>0
        contrast = 10*log10(vEnergy/bEnergy);
    elseif bEnergy==0 && vEnergy>0
        contrast = Inf;
    else
        contrast = NaN; % Both zero, or no background: the ratio is undefined.
    end
    stats.available = true; stats.reason = 'ok';
    if bCount==0, stats.reason = 'selected window available; no valid background observations'; end
    stats.selectedBinIndices = find(vibrationMask);
    stats.selectedRegisteredLeftBinRange0 = ids([best,best+nWindow-1]).';
    stats.selectedBinCenterRangeM = z([best,best+nWindow-1]).';
    stats.selectedWindowEdgesM = [z(best)-step/2,z(best+nWindow-1)+step/2];
    stats.backgroundBinMask = backgroundMask;
    stats.nBackgroundBins = nnz(backgroundMask);
    stats.vibrationObservationCount = vCount;
    stats.backgroundObservationCount = bCount;
    stats.vibrationPossibleObservationCount = vPossible;
    stats.backgroundPossibleObservationCount = bPossible;
    stats.vibrationCoverageFraction = vCount/stats.vibrationPossibleObservationCount;
    stats.backgroundCoverageFraction = bCount/max(1,stats.backgroundPossibleObservationCount);
    stats.vibrationSquaredPhaseSumRad2 = vSum;
    stats.backgroundSquaredPhaseSumRad2 = bSum;
    stats.vibrationEnergyRad2 = vEnergy; stats.backgroundEnergyRad2 = bEnergy;
    stats.vibrationRmsRad = sqrt(vEnergy); stats.backgroundRmsRad = sqrt(bEnergy);
    stats.energyContrastDb = contrast;
    stats.vibrationValidEnergyRad2 = vSum/vCount;
    stats.backgroundValidEnergyRad2 = NaN;
    if bCount>0, stats.backgroundValidEnergyRad2 = bSum/bCount; end
    stats.validObservationEnergyContrastDb = ...
        10*log10(stats.vibrationValidEnergyRad2/stats.backgroundValidEnergyRad2);
    stats.vibrationCoverageWeightedEnergyRad2 = vSum/vPossible;
    stats.backgroundCoverageWeightedEnergyRad2 = NaN;
    if bPossible>0, stats.backgroundCoverageWeightedEnergyRad2 = bSum/bPossible; end
end

function annotate_phase_energy_figure13_local(ax,stats)
% Only adds graphics to Figure 13; the phase curves are left unchanged.
    if ~stats.available
        subtitle(ax,['Phase-energy statistics unavailable: ' stats.reason], ...
            'Interpreter','none','FontSize',9);
        return;
    end
    wasHeld = ishold(ax); hold(ax,'on');
    h = gobjects(0); labels = {};
    if isfinite(stats.vibrationRmsRad)
        h(end+1) = yline(ax,stats.vibrationRmsRad,'r--','LineWidth',1.5);
        labels{end+1} = sprintf('Vibration RMS = %.4g rad',stats.vibrationRmsRad);
    end
    if isfinite(stats.backgroundRmsRad)
        h(end+1) = yline(ax,stats.backgroundRmsRad,'k-.','LineWidth',1.5);
        labels{end+1} = sprintf('Background RMS = %.4g rad',stats.backgroundRmsRad);
    end
    limits = ylim(ax);
    level = max([stats.vibrationRmsRad,stats.backgroundRmsRad]);
    if isfinite(level) && level>=limits(2)
        limits(2) = level+0.05*max(level,limits(2)-limits(1));
        ylim(ax,limits);
    end
    edgesKm = stats.selectedWindowEdgesM/1e3;
    band = patch(ax,edgesKm([1 2 2 1]),limits([1 1 2 2]),[1 .75 .15], ...
        'FaceAlpha',0.22,'EdgeColor','none','HandleVisibility','off', ...
        'HitTest','off','Tag','PhaseEnergyVibrationWindow');
    uistack(band,'bottom');
    xline(ax,edgesKm(1),':','Color',[.65 .35 0],'HandleVisibility','off');
    xline(ax,edgesKm(2),':','Color',[.65 .35 0],'HandleVisibility','off');
    text1 = sprintf(['Selected %.2f--%.2f m (%d bins, %.3f m); ', ...
        'Ev = %.4g rad^2; Eb = %.4g rad^2; contrast = %.2f dB'], ...
        stats.selectedWindowEdgesM,stats.nWindowBins,stats.windowWidthM, ...
        stats.vibrationEnergyRad2,stats.backgroundEnergyRad2,stats.energyContrastDb);
    text2 = sprintf(['All %d frames; valid-observation denominator; ', ...
        'coverage vibration %.2f%% / background %.2f%%; max-window selection'], ...
        stats.nFrames,100*stats.vibrationCoverageFraction,100*stats.backgroundCoverageFraction);
    subtitle(ax,{text1,text2},'Interpreter','none','FontSize',9);
    if ~isempty(h), legend(ax,h,labels,'Location','northeast','Box','off'); end
    if ~wasHeld, hold(ax,'off'); end
end

function result = center_bin_vibration_local(phase,zGauge,tSlow,stats,cfg,ref)
% Manuscript Figs. 13 and 15: fit the selected gauge's longest finite
% slow-time interval and normalize both spectra to the recovered peak.
% Read the exact middle bin of the selected window. Do not average or refilter.
    nFrame=size(phase,2);
    result=struct('available',false,'reason','no selected energy window', ...
        'selectionMethod','exact middle bin of the selected phase-energy window', ...
        'phaseSource','existing lowpass/detrended/DC-free phaseMap', ...
        'centerBinIndex',NaN,'centerDistanceM',NaN,'windowPosition',NaN, ...
        'tSlow',tSlow,'fullRecordFrameCount',nFrame, ...
        'frameIndices',[],'validCoverageFraction',0,'continuousRunCoverageFraction',0, ...
        'tracePhaseRad',nan(1,nFrame),'traceRecoveredRad',nan(1,nFrame), ...
        'toneFitRad',nan(1,nFrame),'frequencyHz',NaN, ...
        'frequencyFitCandidateHz',NaN,'sineFitCorrelation',NaN, ...
        'F',[],'recoveredSpectrumDb',[],'toneFitSpectrumDb',[], ...
        'spatialAverageApplied',false,'additionalPhaseFilterApplied',false, ...
        'missingValuesFilled',false,'frequencyPriorUsed',false);
    if ~stats.available,return;end
    position=ceil(numel(stats.selectedBinIndices)/2);
    row=stats.selectedBinIndices(position);
    x=double(phase(row,:));
    result.centerBinIndex=row;result.centerDistanceM=zGauge(row);
    result.windowPosition=position;result.windowBinIndices=stats.selectedBinIndices;
    result.tracePhaseRad=x;result.validCoverageFraction=mean(isfinite(x));
    frames=waveform_longest_finite_run_local(isfinite(x)&isfinite(tSlow));
    result.frameIndices=frames;
    result.continuousRunCoverageFraction=numel(frames)/nFrame;
    if numel(frames)<4
        result.reason='middle bin has no continuous reliable interval of at least four frames';return;
    end
    trace=x(frames).';t=double(tSlow(frames)).';
    result.traceRecoveredRad(frames)=trace;
    result.FsSlow=cfg.FsBB/ref.NrepBase;
    if max(trace)-min(trace)<=eps(max(1,max(abs(trace))))
        result.reason='middle-bin reliable interval has no resolvable phase variation';return;
    end
    [F,mag]=one_sided_spectrum_local(trace,result.FsSlow);
    [frequency,fitInfo]=estimate_waveform_frequency_local( ...
        trace,t,result.FsSlow,cfg.vibBandHzUser,F,mag);
    tc=t-mean(t);
    design=[sin(2*pi*frequency*tc),cos(2*pi*frequency*tc),ones(numel(tc),1)];
    fitted=design*(design\trace);
    result.toneFitRad(frames)=fitted;
    [fitF,fitMagnitude]=one_sided_spectrum_local(fitted,result.FsSlow);
    assert(isequal(F,fitF),'Recovered/fit spectrum grids disagree.');
    spectrumReference=max(mag)+eps;
    result.F=F;
    result.recoveredSpectrumDb=20*log10(mag/spectrumReference+eps);
    result.toneFitSpectrumDb=20*log10(fitMagnitude/spectrumReference+eps);
    result.spectrumNormalization='shared maximum of the recovered-trace magnitude spectrum';
    result.frequencyFitCandidateHz=frequency;
    result.frequencyFitInfo=fitInfo;
    result.observedCycles=frequency*(t(end)-t(1));
    result.frequencyResolved=result.observedCycles>=cfg.vibrationMinObservedCycles;
    if result.frequencyResolved,result.frequencyHz=frequency;end
    result.sineFitCorrelation=corr_local(trace,fitted);
    result.available=true;result.reason='ok';
    if ~result.frequencyResolved,result.reason='tone fit has fewer than two measured cycles';end
    fprintf('Selected window middle bin       : gauge row %d, window bin %d/%d, %.6f m\n', ...
        row,position,numel(stats.selectedBinIndices),result.centerDistanceM);
    fprintf('Middle-bin continuous support    : frames %d--%d/%d (%.3f%%); original gaps retained\n', ...
        frames(1),frames(end),nFrame,100*result.continuousRunCoverageFraction);
    fprintf('Data-derived tone fit            : %.6f Hz; correlation %.6f; %.3f observed cycles\n', ...
        frequency,result.sineFitCorrelation,result.observedCycles);
end

function result=make_summary_local(cfg,ref,rxMeta,nFrame,timingMetricDb, ...
        timingDriftInfo,phaseQualityInfo,zGauge,frequencyBandInfo,phaseEnergyStats,centerBinResult)
    result=struct('rxCsv',cfg.rxCsv,'outFile',cfg.outFile, ...
        'frequencyDiversityMethod',frequencyBandInfo.selectedMethod, ...
        'frequencyDiversityViewCount',frequencyBandInfo.selectedCount, ...
        'frequencySubbandCount',nnz(frequencyBandInfo.selectedNames~="FULL"), ...
        'frequencySelectedViews',frequencyBandInfo.selectedNames, ...
        'frequencyFusionAlgorithm','fixed_whitened_frequency_channel_pca', ...
        'phaseBand_Hz',cfg.phaseBand_Hz,'phaseFilterOrder',cfg.phaseFilterOrder, ...
        'removeLinearDrift',true,'nEff',cfg.nEff, ...
        'distanceScale',cfg.distanceScale,'distanceOffsetM',cfg.distanceOffsetM, ...
        'effectiveGaugeRangeM',[zGauge(1),zGauge(end)],'nGauge',numel(zGauge), ...
        'gaugeLengthM',cfg.gaugeSamp*ref.dz,'gaugeSamples',cfg.gaugeSamp, ...
        'dzM',ref.dz,'nFrame',nFrame,'scopeFsHz',cfg.FsScope, ...
        'timingMetricMedianDb',median(timingMetricDb), ...
        'delayResidualStdSamples',timingDriftInfo.delayResidualStdSamples, ...
        'frameDelayCorrectionMode',timingDriftInfo.delayCorrectionMode, ...
        'phaseObservationRejectedFraction',phaseQualityInfo.observationRejectedFraction, ...
        'phaseProcessedCoverageFraction',phaseQualityInfo.processedCoverageFraction, ...
        'phaseMinEndpointNoiseRatio',cfg.phaseMinEndpointNoiseRatio, ...
        'phaseEnergyStatistics',phaseEnergyStats, ...
        'selectedDistanceM',centerBinResult.centerDistanceM, ...
        'selectedCenterBinIndex',centerBinResult.centerBinIndex, ...
        'dominantFreqHz',centerBinResult.frequencyHz, ...
        'toneFitCandidateHz',centerBinResult.frequencyFitCandidateHz, ...
        'sineFitCorr',centerBinResult.sineFitCorrelation, ...
        'centerBinReliableCoverageFraction',centerBinResult.validCoverageFraction, ...
        'centerBinContinuousCoverageFraction',centerBinResult.continuousRunCoverageFraction, ...
        'spatialAverageApplied',false,'additionalPhaseFilterApplied',false, ...
        'retainedFigureNumbers',13:16);
    if isfield(rxMeta,'FsFromTimeColumn'),result.scopeFsFromCsvHz=rxMeta.FsFromTimeColumn;end
end

function plot_center_bin_vibration_local(result,cfg,label)
    figure(16);clf;set(gcf,'Name',['Figure 16: ' label ' selected-window middle-bin vibration'], ...
        'NumberTitle','off');
    tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
    ax1=nexttile;
    plot(ax1,result.tSlow*1e3,result.traceRecoveredRad,'LineWidth',1.2);hold(ax1,'on');
    plot(ax1,result.tSlow*1e3,result.toneFitRad,'--','LineWidth',1.2);
    grid(ax1,'on');xlabel(ax1,'Slow time (ms)');ylabel(ax1,'Differential phase (rad)');
    legend(ax1,{'recovered','data-derived tone fit'},'Location','best','Box','off');
    if result.available
        title(ax1,sprintf('%s window bin %d/%d, z = %.3f m; fitted f = %.3f Hz, r = %.4f', ...
            label,result.windowPosition,numel(result.windowBinIndices),result.centerDistanceM, ...
            result.frequencyFitCandidateHz,result.sineFitCorrelation));
        subtitle(ax1,sprintf('Continuous reliable support %.2f%%; %s', ...
            100*result.continuousRunCoverageFraction,result.reason),'Interpreter','none');
    else
        title(ax1,[label ' middle-bin waveform: ' result.reason],'Interpreter','none');
    end
    if numel(result.tSlow)>1,xlim(ax1,1e3*result.tSlow([1 end]));end
    ax2=nexttile;
    if result.available
        plot(ax2,result.F,result.recoveredSpectrumDb,'LineWidth',1.2);hold(ax2,'on');
        plot(ax2,result.F,result.toneFitSpectrumDb,'--','LineWidth',1.2);
        legend(ax2,{'recovered trace','data-derived tone fit'},'Location','best','Box','off');
    else
        text(ax2,.5,.5,'No defensible continuous interval for the spectrum/tone fit', ...
            'Units','normalized','HorizontalAlignment','center');
    end
    grid(ax2,'on');xlabel(ax2,'Frequency (Hz)');ylabel(ax2,'Normalized magnitude (dB)');
    xlim(ax2,cfg.vibBandHzUser);ylim(ax2,[-80 5]);
    title(ax2,'Same reliable interval and shared recovered-spectrum normalization');
end

function plot_phase_heatmaps_local(phase,zGauge,tSlow,cfg,label,region)
% The local view corresponds to manuscript Figs. 11(a) and 12(a).
% Both views display the same processed phase samples on the registered grid.
% Every pixel is the existing processed phase; no interpolation or normalization.
    limits=double(cfg.phaseHeatmapCaxisRad(:).');
    assert(numel(limits)==2&&all(isfinite(limits))&&limits(2)>limits(1), ...
        'phaseHeatmapCaxisRad must be two increasing finite values.');
    localRange=double(cfg.phaseHeatmapLocalRangeM(:).');
    assert(numel(localRange)==2&&all(isfinite(localRange))&&localRange(2)>localRange(1), ...
        'phaseHeatmapLocalRangeM must be two increasing finite values.');
    common=region.gaugeMask;
    % Intersect the requested local view with the SAME retained common grid.
    localLimits=[max(localRange(1),region.plotEdgesM(1)), ...
        min(localRange(2),region.plotEdgesM(2))];
    assert(localLimits(2)>localLimits(1), ...
        'The local heatmap range does not overlap the common comparison region.');
    masks={common,common & zGauge>=localRange(1)&zGauge<=localRange(2)};
    for k=1:2
        figure(13+k);clf;
        if k==1,kind='full distance';else,kind='local distance';end
        set(gcf,'Name',sprintf('Figure %d: %s %s phase heatmap',13+k,label,kind),'NumberTitle','off');
        ax=gca;rows=masks{k};
        if any(rows)
            values=phase(rows,:);
            im=imagesc(ax,tSlow*1e3,zGauge(rows),values);
            im.AlphaData=isfinite(values);im.AlphaDataMapping='none';
            axis(ax,'xy');colormap(ax,turbo(256));
            color=colorbar(ax);color.Label.String='Differential phase (rad)';
            set(ax,'CLim',limits,'Color','w');
        else
            text(ax,.5,.5,'No processed distance bins in this range', ...
                'Units','normalized','HorizontalAlignment','center');
        end
        xlabel(ax,'Slow time (ms)');ylabel(ax,'Distance-bin position (m)');
        title(ax,sprintf('%s differential phase: %s',label,kind));
        if k==1
            ylim(ax,region.plotEdgesM);
        else
            ylim(ax,localLimits);
        end
        if numel(tSlow)>1,xlim(ax,1e3*tSlow([1 end]));end
    end
end

function [zRegistered,zGaugeRegistered,info] = register_second_column_distance_axis_local(zNative,zGaugeNative,nativeLeftBin0,start0,cfg,ref)
% Eq. (4) sets the bin spacing. Here CH2 gives the transmit time
% relative to the first scope sample. With a shared clock, a calibrated
% start trigger can supply that offset directly. The integer shift relabels
% gauge centers without resampling the phase traces.
    stepM=cfg.distanceScale*ref.dz;
    info=struct('enabled',true, ...
        'usage','post-DSP constant distance-axis registration only', ...
        'decoderColumn',cfg.rxColumn,'timeReferenceColumn',cfg.timeReferenceColumn, ...
        'phaseSamplesChanged',false,'decoderFrameStartsChanged',false, ...
        'slowTimeChanged',false,'clockCorrectionFromSecondColumn',false, ...
        'interpolationApplied',false,'absoluteDistanceCalibratedBySecondColumn',false, ...
        'nativeDecoderStartBB1',start0,'binSpacingM',stepM, ...
        'estimatedOffsetBins',0,'appliedOffsetBins',0, ...
        'exactDistanceCorrectionM',0,'appliedDistanceCorrectionM',0, ...
        'roundingResidualM',0,'extraDistanceOffsetM',cfg.timeReferenceDistanceOffsetM, ...
        'extraDistanceOffsetAppliedM',0, ...
        'nativeChannelDistanceM',zNative,'nativeGaugeDistanceM',zGaugeNative, ...
        'registeredChannelDistanceM',zNative,'registeredGaugeDistanceM',zGaugeNative, ...
        'commonGaugeLeftBinIndex0',double(nativeLeftBin0));
    assert(isequal(cfg.rxColumn,1)&&isequal(cfg.timeReferenceColumn,2), ...
        'The decoder must use column 1 and the independent time reference column 2.');
    assert(isscalar(cfg.timeReferenceDistanceOffsetM)&&isfinite(cfg.timeReferenceDistanceOffsetM), ...
        'timeReferenceDistanceOffsetM must be a finite common calibration offset.');
    [q,qMeta]=read_time_reference_column_local(cfg.rxCsv, ...
        cfg.timeReferenceColumn,cfg.timeReferenceMaxScopeSamples);
    [template,templateSource]=build_q_time_template_local(cfg,ref);
    timing=estimate_q_time_origin_local(q,template,cfg,ref);
    % All timing indices below are one-based. The modulo chooses the Q
    % pulse in the same nominal repetition period as the native decoder.
    qOriginBB1=1+mod(timing.firstPulseLagScope0*cfg.FsBB/cfg.FsScope,ref.NrepBase);
    deltaBins=mod(start0-qOriginBB1+ref.NrepBase/2,ref.NrepBase)-ref.NrepBase/2;
    shiftBins=round(deltaBins); % Relabel the existing bins; no fractional resampling.
    exactM=deltaBins*stepM+cfg.timeReferenceDistanceOffsetM;
    appliedM=shiftBins*stepM+cfg.timeReferenceDistanceOffsetM;
    zRegistered=zNative+appliedM;
    zGaugeRegistered=zGaugeNative+appliedM;
    info.qOriginBB1=qOriginBB1;
    info.estimatedOffsetBins=deltaBins;
    info.appliedOffsetBins=shiftBins;
    info.exactDistanceCorrectionM=exactM;
    info.appliedDistanceCorrectionM=appliedM;
    info.extraDistanceOffsetAppliedM=cfg.timeReferenceDistanceOffsetM;
    info.roundingResidualM=exactM-appliedM;
    info.qReader=qMeta;info.qTemplateSource=templateSource;info.qTiming=timing;
    info.registeredChannelDistanceM=zRegistered;
    info.registeredGaugeDistanceM=zGaugeRegistered;
    info.commonGaugeLeftBinIndex0=double(nativeLeftBin0)+shiftBins;
    fprintf('CH2 timing ONLY (no decoding)     : Q origin %.6f BB samples (1-based); %d pulses, median |r| %.6f\n', ...
        qOriginBB1,numel(timing.pulseLagsScope0),median(timing.pulseCorrelations));
    fprintf('Distance-axis registration       : %.6f estimated bins -> %+d integer bins; %+.6f m\n', ...
        deltaBins,shiftBins,appliedM);
    fprintf('Axis quantization residual       : %+.6f m; Q-derived clock %.3f ppm (diagnostic ONLY)\n', ...
        info.roundingResidualM,timing.periodDeviationPpm);
    fprintf('Distance origin note             : fixed Q-cable/optical delays still require external calibration.\n');
end

function [q,meta]=read_time_reference_column_local(filename,column,maxSamples)
% Preserve every ADC row. Never remove NaNs and thereby move the time axis.
    fid=fopen(filename,'r');assert(fid>=0,'Cannot open CH2 timing CSV: %s',filename);
    cleaner=onCleanup(@()fclose(fid));
    skipped=0;found=false;
    for k=1:100
        position=ftell(fid);line=fgetl(fid);
        if ~ischar(line),break;end
        tokens=strtrim(strsplit(strtrim(line),','));values=str2double(tokens);
        numericTokens=~isnan(values)|strcmpi(tokens,'NaN');
        if numel(tokens)>=column&&all(numericTokens)
            fseek(fid,position,'bof');found=true;break;
        end
        skipped=skipped+1;
    end
    assert(found,'No numeric ADC rows found for the CH2 timing reference.');
    assert(isscalar(maxSamples)&&isfinite(maxSamples)&&maxSamples>=1, ...
        'timeReferenceMaxScopeSamples must be a finite positive sample count.');
    fmt=[repmat('%*f',1,column-1),'%f%*[^\n]'];
    q = read_numeric_column_blocks_local(fid,fmt,floor(maxSamples));
    assert(~isempty(q)&&all(isfinite(q)), ...
        'CH2 contains missing/nonfinite ADC observations. Timing cannot discard rows.');
    meta=struct('filename',filename,'column',column,'samplesRead',numel(q), ...
        'headerLinesSkipped',skipped,'rowsDiscarded',0,'dcForTimingOnly',median(q));
end

function [template,source]=build_q_time_template_local(cfg,ref)
    % Resample one AWG Q period to the oscilloscope rate for CH2 correlation.
    q=imag(double(ref.qDrive(:)));
    source=[cfg.txReferenceMat ' : imag(references.ofdmDrivePeriod512MSa)'];
    assert(numel(q)==round(ref.NrepBase*cfg.FsAwg/cfg.FsBB)&&all(isfinite(q)), ...
        'CH2 template must contain exactly one exported AWG repetition period.');
    [up,down]=rat(cfg.FsScope/cfg.FsAwg,1e-12);
    assert(up<=1e5&&down<=1e5,'Unreasonable CH2 template resampling ratio.');
    template=resample(q,up,down);
    template=template-mean(template);
    assert(sum(template.^2)>0,'CH2 timing template is constant.');
end

function timing=estimate_q_time_origin_local(q,template,cfg,ref)
% Normalized correlation tolerates gain, DC and monitor polarity. Fit a
% pulse train for a capture-level zero; measured PRI is DIAGNOSTIC ONLY.
    q=double(q(:));q=q-median(q);template=double(template(:));
    n=numel(template);m=numel(q);validLength=m-n+1;
    nominalPeriod=ref.NrepBase*cfg.FsScope/cfg.FsBB;
    assert(validLength>nominalPeriod*(cfg.timeReferenceMinPeriods-1), ...
        'CH2 timing prefix is too short. Increase timeReferenceMaxScopeSamples.');
    nfft=2^nextpow2(m+n-1);
    correlation=real(ifft(fft(q,nfft).*conj(fft(template,nfft))));
    correlation=correlation(1:validLength);
    sumQ=[0;cumsum(q)];sumQ2=[0;cumsum(q.^2)];
    energy=sumQ2(n+1:end)-sumQ2(1:end-n)- ...
        (sumQ(n+1:end)-sumQ(1:end-n)).^2/n;
    denominator=sqrt(max(energy,0)*sum(template.^2));
    score=abs(correlation)./max(denominator,realmin);
    score(denominator<=sqrt(eps)*max(denominator))=0;
    [bestScore,firstIndex]=max(score);
    assert(bestScore>=cfg.timeReferenceMinCorrelation, ...
        'CH2 does not match the exported Q waveform (best |r| %.4f). Check the capture/reference.',bestScore);
    seed=firstIndex-1;radius=96;
    ordinals=ceil(-seed/nominalPeriod):floor((validLength-1-seed)/nominalPeriod);
    lags=[];strength=[];orders=[];ambiguity=[];
    for order=ordinals
        predicted=seed+order*nominalPeriod;
        lo=max(1,round(predicted)+1-radius);hi=min(validLength,round(predicted)+1+radius);
        [peak,ii]=max(score(lo:hi));index=lo+ii-1;
        if peak<cfg.timeReferenceMinCorrelation,continue;end
        delta=0;
        if index>1&&index<validLength
            v=score(index-1:index+1);curvature=v(1)-2*v(2)+v(3);
            if curvature<0,delta=max(-0.5,min(0.5,0.5*(v(1)-v(3))/curvature));end
        end
        % Carrier sidelobes are recorded rather than interpreted as a new
        % independent pulse or as a reason to change a decoding window.
        other=score(lo:hi);other(abs((lo:hi).'-index)<=2)=0;
        ambiguity(end+1,1)=peak/(max(other)+eps); %#ok<AGROW>
        lags(end+1,1)=index-1+delta;strength(end+1,1)=peak;orders(end+1,1)=order; %#ok<AGROW>
    end
    assert(numel(lags)>=cfg.timeReferenceMinPeriods, ...
        'CH2 has only %d reliable repeated Q pulses; at least %d required.',numel(lags),cfg.timeReferenceMinPeriods);
    design=[ones(numel(orders),1),orders];fit=design\lags;
    residual=lags-design*fit;
    assert(max(abs(residual))<2, ...
        'CH2 pulse-train fit is inconsistent (max residual %.3f scope samples).',max(abs(residual)));
    firstLag=mod(fit(1),fit(2));
    timing=struct('firstPulseLagScope0',firstLag,'pulseLagsScope0',lags, ...
        'pulseOrdinals',orders,'pulseCorrelations',strength, ...
        'localPeakToSidelobeRatio',ambiguity,'nominalPeriodScopeSamples',nominalPeriod, ...
        'measuredPeriodScopeSamples',fit(2),'periodDeviationPpm',1e6*(fit(2)/nominalPeriod-1), ...
        'pulseFitResidualScopeSamples',residual,'scopeSampleRateHz',cfg.FsScope, ...
        'templateSampleCount',n,'readSampleCount',m,'scopeIndicesAreZeroBased',true, ...
        'dcAndGainAndPolarityInvariantCorrelation',true,'clockEstimateAppliedToDSP',false);
end

function region = select_post_dsp_common_region_local(zGauge,timeReference,cfg,ref)
% Geometry-only selection AFTER all channel/phase DSP and CH2 registration.
% The two standalone receivers use the same explicit common support contract;
% no result file or execution order is needed to reproduce the comparison.
    z=double(zGauge(:));ids=double(timeReference.commonGaugeLeftBinIndex0(:));
    assert(numel(z)==numel(ids)&&numel(z)>1&&all(diff(ids)==1), ...
        'The registered gauge grid must have contiguous integer bin IDs.');
    step=cfg.distanceScale*ref.dz;
    region=struct('enabled',true, ...
        'stage','display and statistics only, after all channel/phase DSP', ...
        'corePhaseDataChanged',false,'nativeDspRoiChanged',false, ...
        'interpolationApplied',false,'missingValuesFilled',false, ...
        'binSpacingM',step,'nativeGaugeCount',numel(z), ...
        'registeredAvailableLeftBinRange0',ids([1,end]).', ...
        'registeredAvailableGaugeCenterRangeM',z([1,end]).');
    support=double(cfg.comparisonCommonLeftBinRange0(:).');
    guardM=double(cfg.comparisonEdgeGuardM);
    assert(numel(support)==2&&all(isfinite(support))&& ...
        all(support==round(support))&&support(2)>support(1), ...
        'comparisonCommonLeftBinRange0 must contain increasing integer gauge-left bin IDs.');
    assert(isscalar(guardM)&&isfinite(guardM)&&guardM>=0, ...
        'comparisonEdgeGuardM must be a finite nonnegative distance.');
    guardBins=max(0,ceil(guardM/step-1e-10));
    retained=support+[guardBins,-guardBins];
    assert(retained(2)-retained(1)+1>=cfg.phaseEnergyWindowBins, ...
        'The guarded common region is shorter than the phase-energy window.');
    % Only retained bins are required; discarded edge bins need not exist.
    % Never silently clip the retained range differently in each receiver.
    if ids(1)>retained(1)||ids(end)<retained(2)
        error('DAS:CommonSupportUnavailable', ...
            ['This capture does not cover the retained common bin support [%d %d] ', ...
             'after excluding %d edge bins per end from configured [%d %d]; ', ...
             'available [%d %d]. Recalculate the paired common support and use ', ...
             'the SAME comparisonCommonLeftBinRange0 in both receivers.'], ...
            retained(1),retained(2),guardBins,support(1),support(2),ids(1),ids(end));
    end
    mask=ids>=retained(1)&ids<=retained(2);
    assert(nnz(mask)==retained(2)-retained(1)+1, ...
        'The configured common region has missing distance-bin indices.');
    region.configuredCommonLeftBinRange0=support;
    region.requestedEdgeGuardM=guardM;
    region.edgeGuardBins=guardBins;
    region.actualEdgeGuardM=guardBins*step;
    rows=find(mask);assert(~isempty(rows),'No common comparison bins remain.');
    region.gaugeMask=mask;region.gaugeRows=rows;
    region.gaugeCount=numel(rows);
    region.commonGaugeLeftBinIndices0=ids(mask);
    region.retainedLeftBinRange0=ids(rows([1,end])).';
    region.gaugeCenterRangeM=z(rows([1,end])).';
    region.plotEdgesM=region.gaugeCenterRangeM+[-step/2,step/2];
    fprintf('Post-DSP common comparison       : left-bin IDs [%d %d], %d gauges; centers %.6f--%.6f m\n', ...
        region.retainedLeftBinRange0,region.gaugeCount,region.gaugeCenterRangeM);
    fprintf('Common-region edge protection    : %d bins per end = %.6f m (requested %.3f m)\n', ...
        region.edgeGuardBins,region.actualEdgeGuardM,region.requestedEdgeGuardM);
end
