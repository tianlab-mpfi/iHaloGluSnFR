function [satmaskdff, throwout1perc, meanf] = refinedmaskdff_satpixels2_intersect(stack, framebefore1, framebefore2, perckeep )

ff=1.4;
dil=4;



%[files, path] = uigetfile('.tif', 'Select All Image Files', 'MultiSelect','on');

%data= bfopen(fullfile(path,files));
%stack=data{1,1}; %cell with all the planes



[j k]= size(stack);
test=stack{j,1};
testend=mean(test, "all");
if testend==0
    j=j-1;
end

%mediandff=zeros(j, 1);

beforeframes=framebefore1:framebefore2; %Which frames are before ligand addition?
afterframes=j-2:j; 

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
fsat=zeros(m, n, length(afterframes));
for a=1:length(afterframes)
%%%%take average of after glut frames
    currframe=afterframes(a);
    fsat(:,:,a)=stack_b{currframe,1};
end
fsatmean=mean(fsat,3);

satmaskdff=zeros(j,1);

sat_mask=edgeCannySegv2(fsatmean, ff, dil);

satmaskonfsat=fsatmean.*sat_mask;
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
%perc1hi= quantile(satmaskonfsat(ind_nonzerosatmask), 0.99) 
ind_nodim=find(satmaskonfsat(indforboth)>perc1low);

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


    %imshow(uint8(throwout1perc.*255))
%saveastiff(uint8(sat_mask.*255), ['~/Documents/GS_Halo/masktest.tif'], struct('overwrite', true)); 
%saveastiff(uint8(throwout1perc.*255), ['~/Documents/GS_Halo/maskrefinedtest.tif'], struct('overwrite', true)); 

 %throwout1perc is the final mask!
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 finalbefore_seg=double(f0mean).*throwout1perc;
 ind_nonzerobefore=find(finalbefore_seg>0);
 meanf0=mean(finalbefore_seg(ind_nonzerobefore));
 meanf=zeros(j, 1);
for b=1:j
    currreg=stack_b{b, 1};
    curr_seg_sat=double(currreg).*throwout1perc;
    ind_nonzero=find(curr_seg_sat>0);
    wholemask_satmask=(mean(curr_seg_sat(ind_nonzero))/meanf0)-1;
    satmaskdff(b)=wholemask_satmask;
    meanf(b)=meanf0;
end


end