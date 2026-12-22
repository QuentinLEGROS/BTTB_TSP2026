function reproduce_correction(mode)
% Default: plot the reported medians without running simulations.
% Use reproduce_correction('test') for the short numerical check.
% Use reproduce_correction('full') to recompute all affected experiments.
if nargin == 0
    mode = 'plot';
end
folder = fileparts(mfilename('fullpath'));
data = readmatrix(fullfile(folder,'median_rmse.csv'),'NumHeaderLines',1);
snr = (-70:5:20)';
assert(isequal(size(data),[38 12]) && all(isfinite(data(:))));
assert(isequal(data(:,1),[6*ones(19,1);7*ones(19,1)]));
assert(isequal(data(:,2),[snr;snr]));
R6 = data(1:19,3:end);
R7 = data(20:38,3:end);
if strcmp(mode,'test') || strcmp(mode,'full')
    assert(strcmpi(pwd,folder),'Run from the correction folder.');
    assert(~isfolder(fullfile(folder,'fig')), ...
        'Use a fresh copy without a fig folder to protect earlier results.');
    if strcmp(mode,'test')
        reference = readmatrix(fullfile(folder,'test_reference.csv'),'NumHeaderLines',0);
        short6 = Figure06(true);
        short7 = Figure07(true);
        values = [short6;short7];
        assert(isequal(size(values),[4 10]) && all(isfinite(values(:))));
        difference = abs(values-reference);
        fprintf('Maximum difference (bins): %.8g\n',max(difference(:)));
        assert(max(difference(:)) <= 0.0000501, ...
            'Test differs from archived rounded outputs. Check paths and MATLAB version.');
        files = fullfile(folder,'fig','TEST_*.png');
        assert(numel(dir(files)) == 10 && numel(dir(fullfile(folder,'fig','TEST_*.fig'))) == 10);
        disp('TEST OK - 40 values and 10 figure pairs checked.');
        return
    end
    Illustrations;
    R6 = Figure06();
    R7 = Figure07();
    delta = abs([R6;R7]-data(:,3:end));
    fprintf('Largest deviation from archived medians in bins: %.6g\n',max(delta(:)));
elseif ~strcmp(mode,'plot')
    error('Choose plot, test or full.');
end
show_curves(snr,R6,6);
show_curves(snr,R7,7);
end

function show_curves(snr,R,number)
% Column 9 is A + PB with 10000 circular complex calibration samples.
columns = [1 2 3 4 9 6 7];
names = {'Carmona/Brevdo','PB','FRI-TLS','RD','Detector A + PB',...
         'FSST ridge','Detector B + PB'};
styles = {'k-x','b-x','g-x','r-x','k--o','b--o','g--o'};
figure('Color','w','Name',sprintf('Original Fig. %d corrected',number));
hold on
for j = 1:numel(columns)
    plot(snr,R(:,columns(j)),styles{j},'LineWidth',1.2);
end
grid on
xlabel('SNR (dB)');
ylabel('Median RMSE (frequency bins)');
legend(names,'Location','southwest','NumColumns',2);
end
