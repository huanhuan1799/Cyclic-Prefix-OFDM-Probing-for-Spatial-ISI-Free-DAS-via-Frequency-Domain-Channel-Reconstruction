%% CP-OFDM transmitter and exact reference for OFDM_DAS_UsedFinal.m
% H. Huang et al., "Cyclic-Prefix OFDM Probing for Spatial-ISI-Free
% Distributed Acoustic Sensing via Frequency-Domain Channel Reconstruction".
% Equation, theorem and figure numbers refer to the manuscript.
%
% Run with the original Soochow.png. The output folder contains one AWG
% period (I, Q, combined IQ and marker CSVs) and the full-precision DAS MAT.
% The waveform summary shows the CP-OFDM spectrum, envelope and frame timing.

scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir)
    scriptDir = pwd;
end
outputDir = fullfile(scriptDir, 'ISACSigTx0608for5200_output');
referenceFile = fullfile(outputDir,'ISACSigTx0608for5200_exact_references.mat');
imageFile = fullfile(scriptDir,'Soochow.png');

%% Experimental settings (Sec. V, Figs. 7 and 8)
fiberLen = 5.2e3;             % One-way fiber length (m)
vg = 3e8/1.5;                 % Nominal group velocity (m/s)
adcRate = 128e6;              % Complex baseband sampling rate Fs (Sa/s)
awgRate = 512e6;              % Sample rate per AWG channel (Sa/s)
shiftFreqHz = 160e6;
qPolarity = +1;
exportTargetPeakPerChannel = 0.90;
m8190aMode = 'high_precision_14bit';
m8190aGranularity = 48;
m8190aMinSegmentLength = 240;
ofdmEdgeGuardFraction = 1/16; % 512 guard bins at each edge
ofdmNullDc = true;
ofdmExcessCpSec = 4e-6;
ofdmCyclicSuffixSec = 1e-6;
burstRiseFallSec = 40e-9;
nOfdmPaprCandidates = 64;
makePlots = true;  % Show the CP-OFDM figure in MATLAB only.
rng(20260608,'twister');  % Reproduce the payload padding and scrambler order.

%% Range grid and cyclic prefix (Sec. III-A and Theorem 1)
% Eq. (4) maps one round-trip delay sample to dz = 0.78125 m.
% Eqs. (43) and (44) give the same grid after channel reconstruction.
Ts = 1/adcRate;
dz = vg*Ts/2;
Mcell = numel(0:dz:fiberLen-dz);
% N >= M and Lcp >= M-1 allow CP removal to turn Eq. (20) into Eq. (21).
% For M = 6656, the 6655-sample memory plus 512 samples of timing margin
% gives the experimental 7167-sample CP. The useful block has 8192 samples.
Nfft     = 2^nextpow2(Mcell);
LcpMin   = Mcell - 1;
LcpExtra = round(ofdmExcessCpSec*adcRate);
Lcp      = LcpMin + LcpExtra;
if Lcp > Nfft
    error('Requested CP exceeds Nfft. Increase Nfft or reduce ofdmExcessCpSec.');
end
Nblock  = Nfft + Lcp;
To_ofdm  = Nblock*Ts;
Tround   = 2*fiberLen/vg;
pulsePerTarget = 1.10*(To_ofdm + Tround);
nOfdmSuffixBB = min(Nfft,max(1,round(ofdmCyclicSuffixSec*adcRate)));

%% Period and zero guard on the AWG grid (Sec. V)
% Round up to a multiple of the segment granularity, the interpolation
% factor and the carrier period in samples. One 96912-sample segment then
% repeats every 189.28125 us with continuous carrier phase.
assert(awgRate >= 125e6 && awgRate <= 8e9,'AWG rate outside the 14-bit mode range.');
assert(shiftFreqHz + adcRate/2 < awgRate/2,'Shifted signal exceeds the AWG Nyquist limit.');
exportFactorExact = awgRate/adcRate;
if abs(exportFactorExact - round(exportFactorExact)) > 1e-12
    error('AWG rate must be an integer multiple of adcRate in this script.');
end
exportFactor = round(exportFactorExact);
[~,carrierSampleQuantum] = rat(shiftFreqHz/awgRate,1e-12);
periodExportQuantum = lcm(m8190aGranularity, exportFactor);
periodExportQuantum = lcm(periodExportQuantum, carrierSampleQuantum);

NperiodExportTarget = pulsePerTarget*awgRate;
NperiodExport = ceil(NperiodExportTarget/periodExportQuantum)*periodExportQuantum;
pulsePer = NperiodExport/awgRate;
NperiodBB = NperiodExport/exportFactor;
assert(NperiodBB == round(NperiodBB),'Period must span whole baseband samples.');
assert(Nblock+nOfdmSuffixBB < NperiodBB,'The cyclic suffix leaves no zero guard.');
assert(mod(NperiodExport,m8190aGranularity)==0 && ...
    NperiodExport>=m8190aMinSegmentLength,'Invalid M8190A segment length.');
carrierCyclesPerPeriod = shiftFreqHz*pulsePer;
assert(abs(carrierCyclesPerPeriod-round(carrierCyclesPerPeriod))<1e-10, ...
    'A repeated segment must contain an integer number of IF cycles.');

%% Active subcarriers and known data symbols (Sec. V, Fig. 7)
% In centered frequency order, remove the two edge guards and DC. Convert
% the mask to MATLAB FFT order before placing the QPSK symbols S[k].
nEdgeGuard = round(ofdmEdgeGuardFraction*Nfft);
activeMaskShift = false(Nfft,1);
activeMaskShift(nEdgeGuard+1:Nfft-nEdgeGuard) = true;
activeMaskShift(Nfft/2+1) = ~ofdmNullDc;
activeBinMask = ifftshift(activeMaskShift);
activeBinCount = nnz(activeBinMask);
% Nact = 7167, df = 15.625 kHz. Eq. (45) gives a nominal resolving
% interval of about 0.893 m from Bocc = Nact*df = 111.984375 MHz.
occupiedBandwidthHz = activeBinCount/Nfft*adcRate;

% The image bits determine the actual QPSK weights used for DAS.
sourceBits = build_payload_local(imageFile,2*activeBinCount);
[sOfdmUseful,sOfdmCP,ofdmPaprDb] = select_ofdm_local( ...
    Nfft,Lcp,activeBinMask,sourceBits,nOfdmPaprCandidates);

% Eq. (19) ends at the last useful sample. Sec. V adds a 128-sample
% cyclic suffix so that the falling edge lies beyond the receiver FFT window.
sOfdmSuffix = sOfdmUseful(1:nOfdmSuffixBB);
sOfdmBurstBB = [sOfdmCP; sOfdmSuffix];
nBurstEdgeExport = max(2,round(burstRiseFallSec*awgRate));
txOfdmEnvelopePeriod = burst_envelope_local(sOfdmBurstBB,exportFactor, ...
    nBurstEdgeExport,NperiodExport);
% Eq. (20): the final channel tap adds M-1 samples to the transmitted block.
echoGuard = NperiodBB - (numel(sOfdmBurstBB) + Mcell - 1);
assert(echoGuard>0,'The complete echo must fit within one repetition period.');

%% AWG upconversion and common I/Q scaling (Sec. V, Fig. 8)
% The real and imaginary parts drive the AWG I and Q channels. A common
% scale preserves their relative amplitudes and the complex waveform.
tExportPeriod = (0:NperiodExport-1).'/awgRate;
carrierPeriod = exp(1j*qPolarity*2*pi*shiftFreqHz*tExportPeriod);
txOfdmDrivePeriod = scale_iq_local(txOfdmEnvelopePeriod.*carrierPeriod,exportTargetPeakPerChannel);
% The exported marker identifies the start of one AWG repetition.
markerWidthSec = 1e-6;
nMarker = max(1, round(markerWidthSec*awgRate));
markerPeriod = zeros(NperiodExport,1);
markerPeriod(1:min(nMarker,NperiodExport)) = 1;

%% Full-precision DAS reference
% The receiver forms the spectrum for Eq. (25) from sOfdmUseful128MSa.
% Its CH2 timing template is the Q component of ofdmDrivePeriod512MSa.
% A shared clock and common trigger can provide this timing in a synchronized setup.
params = struct('Nfft',Nfft,'Lcp',Lcp,'Nblock',Nblock, ...
    'NperiodBB',NperiodBB,'nOfdmBurstBB',numel(sOfdmBurstBB), ...
    'activeBinMask',activeBinMask,'adcRate',adcRate,'fiberLen',fiberLen, ...
    'pulsePer',pulsePer,'awgRate',awgRate,'shiftFreqHz',shiftFreqHz);
references = struct('sOfdmUseful128MSa',sOfdmUseful, ...
    'sOfdmCP128MSa',sOfdmCP,'ofdmDrivePeriod512MSa',txOfdmDrivePeriod);

% Preserve the exact samples of a compatible previous run. Do not overwrite
% an inconsistent reference used to demodulate an existing recording.
if isfile(referenceFile)
    saved = load(referenceFile,'params','references');
    names = fieldnames(params);
    for k = 1:numel(names)
        key = names{k};
        assert(isequaln(saved.params.(key),params.(key)), ...
            'Existing reference differs in params.%s. Check the acquisition settings.',key);
    end
    names = fieldnames(references);
    for k = 1:numel(names)
        key = names{k};
        x = saved.references.(key);
        y = references.(key);
        assert(isequal(size(x),size(y)) && norm(x-y)<1e-10*(norm(y)+eps), ...
            'Existing reference differs in %s. Check the original payload and settings.',key);
        references.(key) = x;
    end
    txOfdmDrivePeriod = references.ofdmDrivePeriod512MSa;
end

%% Export one period per file at the original AWG precision
if ~isfolder(outputDir), mkdir(outputDir); end
periodUsText = regexprep(sprintf('%.6f',pulsePer*1e6),'[.]?0+$','');
periodTag = [strrep(periodUsText,'.','p'),'us'];
nameStem = sprintf('M8190A_%s_160MHz_512MSa_%s', periodTag, ...
    strrep(m8190aMode, '_', '-'));
ofdmStem = fullfile(outputDir,[nameStem '_ISAC_CPOFDM128MGrid_112MHzOcc']);
iData = real(txOfdmDrivePeriod);
qData = imag(txOfdmDrivePeriod);
write_csv_local(iData,[ofdmStem '_I.csv'],'%.10f');
write_csv_local(qData,[ofdmStem '_Q.csv'],'%.10f');
write_csv_local([iData,qData],[ofdmStem '_IQ.csv'],'%.10f');
write_csv_local(markerPeriod,fullfile(outputDir,[nameStem '_MARKER_REFERENCE.csv']),'%.0f');
save(referenceFile,'params','references','-v7.3');

fprintf('CP-OFDM: %d active bins, %.6f MHz, %.3f dB PAPR.\n', ...
    activeBinCount,occupiedBandwidthHz/1e6,ofdmPaprDb);
fprintf('AWG: %d samples per period (%.6f us). DAS reference: %s\n', ...
    NperiodExport,pulsePer*1e6,referenceFile);

%% CP-OFDM waveform summary (Sec. V)
if makePlots
    plot_ofdm_local(params,txOfdmDrivePeriod,txOfdmEnvelopePeriod,Mcell);
end

%% QPSK payload and CP-OFDM synthesis (Sec. III-A and Sec. V)
function sourceBits = build_payload_local(filename,bitCapacity)
    % The supplied 1-bit PNG is byte-for-byte the image sent in the experiment.
    % Read it directly: re-encoding can change its tIME chunk and the QPSK bins.
    fid = fopen(filename,'rb');
    assert(fid>=0,'Cannot open the original Soochow.png.');
    cleaner = onCleanup(@() fclose(fid));
    imageBytes = fread(fid,Inf,'*uint8');
    checksum = weighted_checksum32_local(imageBytes);
    assert(numel(imageBytes)==1748 && checksum==204706085, ...
        'Use the original Soochow.png supplied with the DAS recordings.');
    info = imfinfo(filename);
    [~,stem,ext] = fileparts(filename);
    nameBytes = uint8([stem ext]).';

    % ISAC0608 header, image record and payload in the transmitted byte order.
    packetBytes = [uint8('ISAC0608').';uint8([3;1;2;0]); ...
        uint8(numel(nameBytes));nameBytes;uint8(2); ...
        uint16_le_local(info.Width);uint16_le_local(info.Height); ...
        uint32_le_local(numel(imageBytes));uint32_le_local(checksum);imageBytes];
    % Generate filler bytes and the final partial byte before the 64 candidates.
    fillerByteCount = floor(bitCapacity/8)-numel(packetBytes);
    assert(fillerByteCount>=0,'The image exceeds the OFDM payload capacity.');
    fillerBytes = uint8(randi([0 255],fillerByteCount,1));
    payloadBytes = [packetBytes;fillerBytes];
    sourceBits = bytes_to_bits_lsb_first_local(payloadBytes);
    tailBitCount = bitCapacity-numel(sourceBits);
    sourceBits = [sourceBits;logical(randi([0 1],tailBitCount,1))];
end

function [usefulBest,cpBest,paprBestDb] = select_ofdm_local( ...
        Nfft,Lcp,activeBinMask,sourceBits,nCandidates)
    nActive = nnz(activeBinMask);
    assert(numel(sourceBits)==2*nActive,'QPSK requires two bits per active bin.');
    paprBestDb = inf;
    usefulBest = [];
    cpBest = [];
    % For the fixed image, test 64 reversible scramblers in seed order.
    % The selection metric is the PAPR of the CP plus the useful samples.
    for kk = 1:max(1,round(nCandidates))
        scrambler = logical(randi([0 1],numel(sourceBits),1));
        txBits = xor(sourceBits,scrambler);
        % Each pair of bits selects one unit-magnitude QPSK weight S[k].
        qpskIndex = double(txBits(1:2:end)) + ...
            2*double(txBits(2:2:end));
        Sk = complex(zeros(Nfft,1));
        Sk(activeBinMask) = exp(1j*(pi/2)*qpskIndex);
        % Eq. (18) uses MATLAB's 1/N-scaled IFFT. The extra factor sets
        % the mean power of the useful symbol to one with Nact active bins.
        useful = (Nfft/sqrt(nActive))*ifft(Sk,Nfft);
        % Eq. (19) copies the last Lcp useful samples to the front.
        cp = [useful(end-Lcp+1:end); useful];
        p = abs(cp).^2;
        paprDb = 10*log10(max(p)/(mean(p)+eps));
        if paprDb < paprBestDb
            paprBestDb = paprDb;
            usefulBest = useful;
            cpBest = cp;
        end
    end
end

%% Interpolation and I/Q normalization
function envelope = burst_envelope_local(samples,factor,nEdge,periodLength)
    % Interpolate the complete burst before applying the two short tapers.
    % The rest of the period is the zero guard used for receiver timing.
    burst = resample(samples,factor,1);
    n = numel(burst);
    assert(n==numel(samples)*factor && n<periodLength,'Unexpected burst length.');
    % Quintic taper with zero first and second derivatives at both ends.
    u = (0:nEdge-1).'/(nEdge-1);
    edge = 10*u.^3 - 15*u.^4 + 6*u.^5;
    burst(1:nEdge) = burst(1:nEdge).*edge;
    burst(end-nEdge+1:end) = burst(end-nEdge+1:end).*flipud(edge);
    envelope = zeros(periodLength,1);
    envelope(1:n) = burst;
end

function drive = scale_iq_local(samples,targetPeak)
    i = real(samples);
    q = imag(samples);
    % Preserve the original zero-offset drive convention, including the
    % sign of exact zeros in the guard interval and the exported CSV files.
    i(i==0) = 0;
    q(q==0) = 0;
    peak = max([abs(i);abs(q)]);
    scale = targetPeak/(peak+eps);
    drive = complex(scale*i,scale*q);
    assert(all(isfinite(drive)) && max([abs(real(drive));abs(imag(drive))])<=1+100*eps, ...
        'Invalid normalized I/Q drive.');
end

%% Packet encoding and CSV output
function bits = bytes_to_bits_lsb_first_local(bytes)
    bytes = uint8(bytes(:));
    bits = false(8*numel(bytes),1);
    for bb = 1:8
        bits(bb:8:end) = logical(bitget(bytes,bb));
    end
end

function bytes = uint16_le_local(value)
    value = uint32(round(double(value)));
    bytes = uint8([bitand(value,255);bitand(bitshift(value,-8),255)]);
end

function bytes = uint32_le_local(value)
    value = double(value);
    bytes = uint8([ ...
        mod(floor(value/2^0),256); ...
        mod(floor(value/2^8),256); ...
        mod(floor(value/2^16),256); ...
        mod(floor(value/2^24),256)]);
end

function checksum = weighted_checksum32_local(bytes)
    bytes = double(uint8(bytes(:)));
    weights = (1:numel(bytes)).';
    checksum = uint32(mod(sum(bytes.*weights),2^32));
end

function write_csv_local(x,filename,precision)
    if any(~isfinite(x(:)))
        error('Cannot write %s because it contains NaN or Inf.', filename);
    end
    fid = fopen(filename,'w');
    if fid < 0
        error('Cannot open %s for writing.', filename);
    end
    cleaner = onCleanup(@() fclose(fid));
    if isvector(x)
        fprintf(fid,[precision '\n'],x);
    else
        fprintf(fid,[precision ',' precision '\n'],x.');
    end
end

%% Spectrum, envelope and frame timing (Sec. V)
function plot_ofdm_local(p,drive,envelope,Mcell)
    adcRate = p.adcRate;
    tUs = (0:numel(drive)-1).'/p.awgRate*1e6;
    magnitude = abs(envelope);
    fig = figure('Name','CP-OFDM transmit waveform','NumberTitle','off', ...
        'Color','w','Position',[80 40 1280 690]);
    tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');

    % One full AWG period, including the zero interval, at the original IF.
    nexttile;
    nfft = 2^nextpow2(numel(drive));
    X = fft(drive(:),nfft);
    f = (0:nfft-1).'/nfft*p.awgRate;
    keep = f <= p.awgRate/2;
    magDb = 20*log10(abs(X)/(max(abs(X))+eps)+eps);
    plot(f(keep)/1e6,magDb(keep),'LineWidth',1.0,'DisplayName','CP-OFDM');
    xlim([0 256]); ylim([-100 5]);
    grid on; box on;
    xlabel('Frequency (MHz)'); ylabel('Normalized magnitude (dB)');
    title('One-period shifted spectrum');
    legend('Location','best','Box','off');

    nexttile;
    plot(tUs,magnitude,'DisplayName','CP-OFDM');
    grid on; box on;
    xlabel(sprintf('Time within %.6f-us period (us)',p.pulsePer*1e6));
    ylabel('Complex-envelope magnitude');
    title('Complete physical probing period');
    legend('Location','best','Box','off');

    % The last 4 us of the CP are the timing margin beyond M-1 samples.
    nexttile([1 2]);
    ofdmEnvelopeN = magnitude/(max(magnitude)+eps);
    LcpMin = Mcell-1;
    LcpExtra = p.Lcp-LcpMin;
    nSuffix = p.nOfdmBurstBB-p.Nblock;
    guardSamples = p.NperiodBB-(p.nOfdmBurstBB+LcpMin);
    tCpMinEndUs = LcpMin/adcRate*1e6;
    tCpEndUs = p.Lcp/adcRate*1e6;
    tUsefulEndUs = p.Nblock/adcRate*1e6;
    tSuffixEndUs = p.nOfdmBurstBB/adcRate*1e6;
    tResponseEndUs = (p.nOfdmBurstBB+LcpMin)/adcRate*1e6;
    tPeriodEndUs = p.pulsePer*1e6;

    hold on;
    boundaries = [0 tCpMinEndUs tCpEndUs tUsefulEndUs tSuffixEndUs tPeriodEndUs];
    colors = [0.25 0.55 0.95; 1.00 0.55 0.10; 0.20 0.75 0.35; ...
              0.70 0.35 0.85; 0.55 0.55 0.55];
    opacity = [0.12 0.24 0.10 0.22 0.08];
    for k = 1:numel(opacity)
        left = boundaries(k);
        right = boundaries(k+1);
        patch([left right right left],[0 0 1.05 1.05],colors(k,:), ...
            'FaceAlpha',opacity(k),'EdgeColor','none');
    end
    plot(tUs, ofdmEnvelopeN, 'k', 'LineWidth',0.75);

    xline(tCpMinEndUs, ':', 'Color',[0.20 0.35 0.70]);
    xline(tCpEndUs, '-', 'Color',[0.90 0.35 0.05], 'LineWidth',1.2);
    xline(tUsefulEndUs, ':', 'Color',[0.10 0.55 0.20]);
    xline(tSuffixEndUs, ':', 'Color',[0.55 0.20 0.70]);
    xline(tResponseEndUs, 'r--', 'LineWidth',1.1);

    text(tCpMinEndUs/2, 1.13, ...
        {'CP correlation transient';sprintf('channel memory: %.3f us',tCpMinEndUs)}, ...
        'HorizontalAlignment','center','FontSize',9,'Interpreter','none');
    text((tCpMinEndUs+tCpEndUs)/2, 1.13, ...
        {'Guaranteed clean CP correlation';sprintf('excess margin: %.3f us', ...
        LcpExtra/adcRate*1e6)}, ...
        'HorizontalAlignment','center','FontSize',9,'Color',[0.80 0.25 0], ...
        'Interpreter','none');
    text((tCpEndUs+tUsefulEndUs)/2, 1.13, ...
        {'Useful OFDM symbol';sprintf('%.3f us',p.Nfft/adcRate*1e6)}, ...
        'HorizontalAlignment','center','FontSize',9,'Interpreter','none');
    text((tUsefulEndUs+tSuffixEndUs)/2, 1.13, ...
        {'Cyclic suffix';sprintf('%.3f us',nSuffix/adcRate*1e6)}, ...
        'HorizontalAlignment','center','FontSize',8,'Interpreter','none');
    text((tSuffixEndUs+tPeriodEndUs)/2, 1.13, ...
        {'TX zero interval';sprintf('%.3f us', ...
        (p.NperiodBB-p.nOfdmBurstBB)/adcRate*1e6)}, ...
        'HorizontalAlignment','center','FontSize',9,'Interpreter','none');
    text(tResponseEndUs, 1.31, ...
        sprintf('Full received response ends: %.3f us; final guard: %.3f us', ...
        tResponseEndUs,guardSamples/adcRate*1e6), ...
        'HorizontalAlignment','right','Color',[0.75 0 0],'FontSize',9);
    text(tCpEndUs/2, 1.31, sprintf('Total CP: %.3f us',tCpEndUs), ...
        'HorizontalAlignment','center','Color',[0.05 0.20 0.55], ...
        'FontWeight','bold','FontSize',9,'Interpreter','none');

    grid on; box on;
    xlabel(sprintf('Time within one %.6f-us period (us)',p.pulsePer*1e6));
    ylabel('Normalized OFDM envelope');
    title(['CP-OFDM frame structure: excess CP margin creates the highlighted ', ...
        'clean correlation window at the end of the CP']);
    xlim([0 tPeriodEndUs]);
    ylim([0 1.38]);
end
