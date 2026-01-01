function [satmaskdff, throwout1perc, sat_mask] = refinedmaskdff_satpixels(stack, framebefore1, framebefore2, perckeep )

ff=1.4;
dil=4;



%[files, path] = uigetfile('.tif', 'Select All Image Files', 'MultiSelect','on');

%data= bfopen(fullfile(path,files));
%stack=data{1,1}; %cell with all the planes



[j k]= size(stack);
%mediandff=zeros(j, 1);
test=stack{j,1};
testend=mean(test, "all");
if testend==0
    j=j-1;
end

beforeframes=framebefore1:framebefore2; %Which frames are before ligand addition?


stack_b=stack;
[m n]=size(stack_b{1,1});
%%%thispart for baseline mean calculation %%%%%%%%%%%%%
f0=zeros(m, n, length(beforeframes));
for a=1:length(beforeframes)
%%%%take average of before glut frames
    currframe=beforeframes(a);
    f0(:,:,a)=stack_b{currframe,1};
end
f0mean=mean(f0,3);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%this part is just for after mask %%%%%%%%%%%%%%%%%%
fall=zeros(m, n, j);
for a=1:j
%%%%take average of after glut frames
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
before_sat=(f0mean).*sat_mask;
beforenonzero=find(before_sat>0 & before_sat<sat);
indforboth=intersect(ind_nonzerosatmask, beforenonzero);
perc1low= quantile(satmaskonfsat(indforboth), 1-perckeep); 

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
 finalbefore_seg=double(f0mean).*throwout1perc;
 ind_nonzerobefore=find(finalbefore_seg>0); %where mask was applied
 meanf0=mean(finalbefore_seg(ind_nonzerobefore));
 meanf=zeros(j, 1);
for b=1:j
    currreg=stack_b{b, 1};
    curr_seg_sat=double(currreg).*throwout1perc;
    ind_nonzero=find(curr_seg_sat>0); %where mask was applied
    wholemask_satmask=(mean(curr_seg_sat(ind_nonzero))/meanf0)-1;
    satmaskdff(b)=wholemask_satmask;
    meanf(b)=meanf0;
end

end