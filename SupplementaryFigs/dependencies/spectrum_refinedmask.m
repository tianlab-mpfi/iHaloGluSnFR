function [meanf_norm, meanf, throwout1perc, sat_mask] = spectrum_refinedmask(stack, perckeep)

ff=1.4;
dil=4;



[j k]= size(stack);
test=stack{j,1};
testend=mean(test, "all");
if testend==0
    j=j-1;
end

stack_b=stack;
[m n]=size(stack_b{1,1});

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%this part is for mask creation %%%%%%%
fall=zeros(m, n, j);
for a=1:j
%%%%take average of everything
    fall(:,:,a)=stack_b{a,1};
end
mip = max(fall, [], 3);

satmaskdff=zeros(j,1);

sat_mask=edgeCannySegv2(mip, ff, dil);

satmaskonfsat=mip.*sat_mask;
%size(satmaskonfsat)

if strcmp(class(stack{1,1}), "uint8")
    sat=255;
end

if strcmp(class(stack{1,1}), "uint12")
    sat=4095;
end

if strcmp(class(stack{1,1}), "uint16")
    sat=65535;
end

ind_nonzerosatmask=find(satmaskonfsat>0 & satmaskonfsat<sat);
perc1low= quantile(satmaskonfsat(ind_nonzerosatmask), 1-perckeep); 
indforboth=ind_nonzerosatmask;
[m n]= size(sat_mask);

    throwout1perc=zeros(m, n);
    for i=1:length(indforboth)
        ind=indforboth(i);
        curval=sat_mask(ind);
        throwout1perc(ind)=curval;
    end

ind_nodim=find(satmaskonfsat.*throwout1perc>perc1low);
    throwout1perc=zeros(m, n);
    for i=1:length(ind_nodim)
        ind=ind_nodim(i);
        curval=sat_mask(ind);
        throwout1perc(ind)=curval;
    end



 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
meanf=zeros(j, 1);
for b=1:j
    currreg=stack_b{b, 1};
    curr_seg_sat=double(currreg).*throwout1perc;
    ind_nonzero=find(curr_seg_sat>0); %where mask was applied
    meanf(b)=mean(curr_seg_sat(ind_nonzero));
end
maxf=max(meanf);
meanf_norm=meanf./maxf;

end