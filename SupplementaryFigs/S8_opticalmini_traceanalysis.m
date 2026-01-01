timeint=0.012; %0.012 for V2.6
%peakthreshold=0.3;
lengthoftimechunk=100;
 
[nregions T]=size(A.DFF)
time=0:T-1;
time=time.*timeint;



%This section is just for plotting parameters!
% for i=1:nregions
%     intermediate=smooth(A.DFF(i,:),3);
%     intermediate=intermediate-median(intermediate);
%     value=quantile(intermediate, 0.95);
%     peakthreshold=3*std(intermediate(intermediate<value));
%     figure
%     findpeaks(intermediate, 1:length(time),'MinPeakDistance',lengthoftimechunk, 'MinPeakHeight',peakthreshold, 'MinPeakWidth', 5)
% end
%%%%%

for i=1:nregions
    intermediate = smooth(A.DFF(i,:), 3);
    intermediate=intermediate-median(intermediate);
    value=quantile(intermediate, 0.95);
    peakthreshold=3*std(intermediate(intermediate<value));
    if peakthreshold<0.2
        peakthreshold=0.2;
    end
    %MinPeakWidth either 5 or 10 depending on sensor
    [pks, locs]=findpeaks(intermediate, 1:length(time),'MinPeakDistance',lengthoftimechunk, 'MinPeakHeight',peakthreshold, 'MinPeakWidth', 10);
    %findpeaks(intermediate, 1:length(time),'MinPeakDistance',lengthoftimechunk, 'MinPeakHeight',peakthreshold)
    peaktime=time(locs)';
    peakvals{i}=A.DFF(i, locs); %original DFF trace grab peak value!)
    tracesforfit=zeros(lengthoftimechunk,length(locs<(T-lengthoftimechunk-1)));
    thalf=zeros(1, length(locs<(T-lengthoftimechunk-1)));
    rsquare=zeros(1, length(locs<(T-lengthoftimechunk-1)));
    
    
    for j=1:length(locs)
        timeforfit=0:(lengthoftimechunk)-1;
        timeforfit=timeforfit.*timeint;
        timeforfit=timeforfit';
        if locs(j)<T-lengthoftimechunk-1
           %currtrace=A.DFF(i, locs(j):locs(j)+lengthoftimechunk-1)';
           currtrace=intermediate(locs(j):locs(j)+lengthoftimechunk-1)';
           currtrace=currtrace';
           currtrace=smooth(currtrace, 3);
           tracesforfit(:,j)=currtrace;
           [maxtrace indmax]=max(currtrace(2:20));
           [mintrace indmin]=min(currtrace(80:100));
           currtrace=currtrace(indmax+1:indmin+79);
           timeforfit=timeforfit(indmax+1:indmin+79);
           [fitresult gof]=createFitdoubleexp(timeforfit-timeforfit(1), currtrace);
           coefficients=coeffvalues(fitresult);
           [maxc index]=max([coefficients(1), coefficients(3)]); %get the term with the max amplitude
           if index==1 && coefficients(2)<0
               coeffuse=2;
           else
               [mincoefficient indextest]=min(coefficients);
               coeffuse=indextest;
           end
           thalf(j)=-log(2)/coefficients(coeffuse);
           rsquare(j)=gof.rsquare;
        end
    end
    alltracesforfit{i}=tracesforfit;
    allrsquare{i}=rsquare;
    allthalf{i}=thalf;
    
end
thalf_flat = [allthalf{:}]'; 
rsquare_flat = [allrsquare{:}]'; 
collapsedpeakvals = [peakvals{:}]';
collapsedalltraces=[alltracesforfit{:}]';


T = table(thalf_flat, rsquare_flat, collapsedpeakvals, ...
    'VariableNames', {'T_half', 'R_square', 'Collapsed_Peak_Values'});
writetable(T, '~/Documents/smoothedcollapsed_data.csv');
writematrix(collapsedalltraces, '~/Documents/alltracesforfit.csv');



%writematrix(A.DFF, '~/Documents/GS_Halo/fullDFFregion.csv');





