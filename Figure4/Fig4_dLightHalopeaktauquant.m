%first filter to only look at pulse==5
T = readtable('~/Documents/GS_Halo/2508_2phalo/DLS/dualcolorDLS_byslice.csv', 'TextType', 'string');
T5=T(T.pulse == 20 | T.pulse == 5, :);
%T5=T;
%T5=T;
T5.Sensor   = string(T5.Sensor);
T5.drug   = string(T5.drug);

T5.time   = double(T5.time);
T5.Animal = string(T5.Animal);
T5.slice  = string(T5.slice);
T5.roi    = string(T5.roi);
T5.pulse    = double(T5.pulse); %added this to the table


[G, groupTable] = findgroups(table(T5.Sensor, T5.drug, T5.Animal, T5.slice, T5.roi, T5.pulse));
groupTable.Properties.VariableNames = {'Sensor', 'drug', 'Animal', 'slice', 'roi', 'pulse'};


%[G, groupTable] = findgroups(table(T5.animal, T5.slice, T5.roi, T5.pulse));
%groupTable.Properties.VariableNames = {'animal', 'slice', 'roi', 'pulse'};

% Define time window
tmin = 2.9;
tmax = 7;

if groupTable.pulse(i)==20
    tmin=3.49;
    tmax=7;
end
% Logical index for time window
inWindow = T5.time >= tmin & T5.time <= tmax;

% Subset to that window
valsInWindow = T5.Averagemaskdff(inWindow);
groupsInWindow = G(inWindow);

% Get peak per group in the time window
peakVals = splitapply(@max, valsInWindow, groupsInWindow);


% Get peak dF/F per group
%peakVals = splitapply(@max, T5.Averagemaskdff, G);

% Make a result table
peakTable = [groupTable, table(peakVals)];
peakTable.Properties.VariableNames{end} = 'PeakAveragemaskdff';
%writetable(peakTable, '~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/JF585_CA3CA1/V26_HPC_JF585_GCaMP6s_allpulse_peaktable.csv');

writetable(peakTable, '~/Documents/GS_Halo/2508_2phalo/DLS/250905_dualcolorDLS_peaktable.csv');


%%%%%%
T5.Sensor   = string(T5.Sensor);
T5.drug   = string(T5.drug);

T5.time   = double(T5.time);
T5.Animal = string(T5.Animal);
T5.slice  = string(T5.slice);
T5.roi    = string(T5.roi);
T5.pulse    = double(T5.pulse); %added this to the table



[G, groupTable] = findgroups(table(T5.Sensor, T5.drug, T5.Animal, T5.slice, T5.roi, T5.pulse));
groupTable.Properties.VariableNames = {'Sensor', 'drug', 'Animal', 'slice', 'roi', 'pulse'};
nGroups = max(G);
tauTable = groupTable;
thalf=zeros(1, nGroups);
rsquare=zeros(1, nGroups);
c1=zeros(1, nGroups);
t1=zeros(1, nGroups);
c2=zeros(1, nGroups);
t2=zeros(1, nGroups);
k=zeros(1, nGroups);
coeffuses=zeros(1, nGroups);



for i = 1:nGroups
   if groupTable.pulse(i)==20
    idx = (G == i) & (T5.time > 3.5 & T5.time < 9);
   else
    idx = (G == i) & (T5.time > 3 & T5.time < 9);
   end
   %idx = (G == i) & (T5.time > 3 & T5.time < 5.5); %this is halo
   t = T5.time(idx);
   y = T5.Averagemaskdff(idx);
   [maxtrace indmax]=max(y);
    %    % Compute differences after the peak
   [mintrace indmin]=max(t); %changed to at the end of time
   currtrace=y(indmax:indmin);
   %tailRange = max(1, indmin-20):indmin;
   %currtrace=currtrace-mean(y(tailRange));
   timeforfit=t(indmax:indmin);
   if strcmpi(groupTable.Sensor{i}, 'dLight3.8')
    [fitresult, gof] = doubleexp_w_baseline_smartguess_smoothdl(timeforfit - timeforfit(1), currtrace);
   else
    [fitresult, gof] = doubleexp_w_baseline_smartguess(timeforfit - timeforfit(1), currtrace);
   end
   %if strcmpi(groupTable.Sensor{i}, 'GCaMP6s')
   %    % Use the custom double exp fit
   %    [fitresult, gof] = doubleexp_w_baseline_gcamp(timeforfit - timeforfit(1), currtrace);
   %else
   %     [fitresult, gof] = doubleexp_w_baseline_smartguess(timeforfit - timeforfit(1), currtrace);
   %end

   figure
   % Plot original trace
    plot(timeforfit, currtrace, 'bo', 'DisplayName', 'Data'); hold on;

    % Evaluate the fit over the same time points
    fittedCurve = feval(fitresult, timeforfit - timeforfit(1));
    plot(timeforfit, fittedCurve, 'r-', 'LineWidth', 2, 'DisplayName', 'Fit');
    title(sprintf('Sensor: %s', groupTable.Sensor{i}));
    drawnow;
   coefficients=coeffvalues(fitresult);
   c1(i)=coefficients(1);
   t1(i)=coefficients(2);
   c2(i)=coefficients(3);
   t2(i)=coefficients(4);
   k(i)=coefficients(5);
   [maxc index]=max([coefficients(1), coefficients(3)]); %get the term with the max amplitude
    if index==1 && coefficients(2)<0
        coeffuse=2;
    elseif index==2 && coefficients(4)<0
        coeffuse=4;
    else
       [mincoefficient indextest]=min([coefficients(2), coefficients(4)]);
       indextest
       if indextest==1
        coeffuse=2;
       elseif indextest==2
        coeffuse=4;
       end
   end
   coeffuses(i)=coeffuse;
   thalf(i)=-log(2)/coefficients(coeffuse);
   rsquare(i)=gof.rsquare;
end
tauTable.thalf = thalf';
tauTable.Rsq = rsquare';
tauTable.c1 = c1';
tauTable.t1 = t1';
tauTable.c2 = c2';
tauTable.t2 = t2';
tauTable.k=k';
tauTable.coeffuse=coeffuses';


writetable(tauTable, '~/Documents/GS_Halo/2508_2phalo/DLS/250905_dualcolorDLS_tautable.csv');







