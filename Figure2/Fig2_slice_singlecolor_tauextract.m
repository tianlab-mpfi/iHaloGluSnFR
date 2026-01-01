%first filter to only look at pulse==5
%T = readtable('~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/V26_M1_byslice.csv', 'TextType', 'string');
%T = readtable('~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/V26_DLS_byslice.csv', 'TextType', 'string');
%T = readtable('~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/V26_HPC_byslice.csv', 'TextType', 'string');
%T = readtable('~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/JF585_CA3CA1/CA3_CA1_JF585_groupbyslice.csv', 'TextType', 'string');

%% V2
%T = readtable('~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/suppfigs/V2_hippo_byslice.csv', 'TextType', 'string');
T = readtable('~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/suppfigs/V2_striatum_byslice.csv', 'TextType', 'string');


T5=T(T.pulse == 20 | T.pulse == 5| T.pulse == 1, :);
%T5=T(T.drug== "no drug", :);



%%now for Tau
%T5 = T(ismember(T.pulse, [1, 5]), :);
%T5=T(T.pulse == 20, :);
[G, groupTable] = findgroups(table(T5.animal, T5.slice, T5.roi, T5.pulse));
groupTable.Properties.VariableNames = {'animal', 'slice', 'roi', 'pulse'};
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
   idx = (G == i) & (T5.time > 3 & T5.time < 7);
   t = T5.time(idx);
   y = T5.Averagemaskdff(idx);
   [maxtrace indmax]=max(y);
        % Compute differences after the peak
     deltas = diff(y(indmax:end));  % starts at indmax, length is shorter by 1
     
     % Find first drop of at least 0.1
     drop_idx_rel = find(deltas <= -0.1, 1, 'first');
      %drop_idx_rel = find(deltas <= -0.05, 1, 'first'); %for HPC
     
     if ~isempty(drop_idx_rel)
         ind_drop = indmax + drop_idx_rel;  % absolute index in y
     else
         ind_drop = indmax;  % no drop found
     end
     indmax=ind_drop;
   [mintrace indmin]=max(t); %changed to at the end of time
   currtrace=y(indmax:indmin);
   %tailRange = max(1, indmin-20):indmin;
   %currtrace=currtrace-mean(y(tailRange));
   timeforfit=t(indmax:indmin);
   
    [fitresult, gof] = doubleexp_w_baseline_smartguess(timeforfit - timeforfit(1), currtrace);


   %figure
   % Plot original trace
    %plot(timeforfit, currtrace, 'bo', 'DisplayName', 'Data'); hold on;

    % Evaluate the fit over the same time points
    %fittedCurve = feval(fitresult, timeforfit - timeforfit(1));
    %plot(timeforfit, fittedCurve, 'r-', 'LineWidth', 2, 'DisplayName', 'Fit');
    %title(sprintf('Sensor: %s', groupTable.Sensor{i}));
    %drawnow;
   coefficients=coeffvalues(fitresult);
   c1(i)=coefficients(1);
   t1(i)=coefficients(2);
   c2(i)=coefficients(3);
   t2(i)=coefficients(4);
   k(i)=coefficients(5);
   % [maxc index]=max([coefficients(1), coefficients(3)]); %get the term with the max amplitude
   %  if index==1 && coefficients(2)<0
   %      coeffuse=2;
   %  elseif index==2 && coefficients(4)<0
   %      coeffuse=4;
   %  else
        [mincoefficient indextest]=min([coefficients(2), coefficients(4)]);
        indextest
        if indextest==1
         coeffuse=2;
        elseif indextest==2
         coeffuse=4;
        end

        if mincoefficient<-200 && coeffuse==2
            coeffuse=4;
        elseif mincoefficient<-200 && coeffuse==4
            coeffuse=2;
        end
   %  end
    %coeffuse=2; %just add this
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

%writetable(tauTable, '~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/250911_V26_M1_tau.csv');
%writetable(tauTable, '~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/250911_V26_DLS_tau.csv');
%writetable(tauTable, '~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/250911_V26_HPC_tau.csv');
%writetable(tauTable, '~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/JF585_CA3CA1/250911_HPC_JF585nodrug_tau.csv');

%writetable(tauTable, '~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/suppfigs/250911_V2_hippo_tau.csv');
%writetable(tauTable, '~/Documents/GS_Halo/MANUSCRIPT_PREP/Slicefig/suppfigs/250911_V2_striatum_tau.csv');






