T = readtable('~/Documents/GS_Halo/240921_testreanalfs/JF635_datgroupbycell.csv', 'TextType', 'string');
%T = readtable('~/Documents/GS_Halo/240921_testreanalfs/JF585/JF585_datgroupbycell.csv', 'TextType', 'string');
%T = readtable('~/Documents/GS_Halo/240921_testreanalfs/JF646/JF646_datgroupbycell.csv', 'TextType', 'string');


T5=T(T.fp_ == 1, :);
T5=T5(T5.sample == "V2.7 184V GPI", :);
T5.originalname  = string(T5.originalname);
T5.sample = string(T5.sample);
T5.dish_cell = string(T5.dish_cell);
T5.fp_    = double(T5.fp_); %added this to the table


[G, groupTable] = findgroups(table(T5.originalname, T5.sample, T5.dish_cell, T5.fp_));
groupTable.Properties.VariableNames = {'originalname', 'sample', 'dish_cell', 'fp'};
nGroups = max(G);
tauTable = groupTable;
thalf=zeros(1, nGroups);
rsquare=zeros(1, nGroups);
c1=zeros(1, nGroups);
t1=zeros(1, nGroups);
c2=zeros(1, nGroups);
t2=zeros(1, nGroups);
coeffuses=zeros(1, nGroups);


for i = 1:nGroups
   idx = (G == i) & (T5.time > 1 & T5.time < 4);
   %idx = (G == i) & (T5.time > 1);
   t = T5.time(idx);
   y = T5.Average(idx);
   [maxtrace indmax]=max(y);

    % Compute differences after the peak
    deltas = diff(y(indmax:end));  % starts at indmax, length is shorter by 1
    
    % Find first drop of at least 0.1
    drop_idx_rel = find(deltas <= -0.1, 1, 'first');
    
    if ~isempty(drop_idx_rel)
        ind_drop = indmax + drop_idx_rel;  % absolute index in y
    else
        ind_drop = indmax;  % no drop found
    end
    indmax=ind_drop;
    ind_drop=indmax;
    %ind_drop=127; %don't look at drop
   [mintrace indmin]=max(t); %changed to at the end of time
   currtrace=y(indmax:indmin);
   tailRange = max(1, indmin-10):indmin;
   currtrace=currtrace-mean(y(tailRange));
   timeforfit=t(indmax:indmin);
   [fitresult gof]=createFit_custom_doubleexp(timeforfit-timeforfit(1), currtrace);
   % Plot original trace
    figure
    plot(timeforfit, currtrace, 'bo', 'DisplayName', 'Data'); hold on;
    
    % Evaluate the fit over the same time points
    fittedCurve = feval(fitresult, timeforfit - timeforfit(1));
    plot(timeforfit, fittedCurve, 'r-', 'LineWidth', 2, 'DisplayName', 'Fit');
    drawnow;
   coefficients=coeffvalues(fitresult);
   c1(i)=coefficients(1);
   t1(i)=coefficients(2);
   c2(i)=coefficients(3);
   t2(i)=coefficients(4);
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
tauTable.coeffuse=coeffuses';

writetable(tauTable, '~/Documents/GS_Halo/240921_testreanalfs/JF635_1p_v27184vtest.csv');


