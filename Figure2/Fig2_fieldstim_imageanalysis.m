[files, path] = uigetfile('.tif','Select All Image Files', 'MultiSelect','on');
beforeframes=70:100;
timeint=0.012;
ff=0.8;
dil=5;
numfiles=numel(files);
numframes=1500;
perckeep=0.7;
selpath=uigetdir("~/Documents/");

sz = [numframes*numfiles 7];
varTypes = ["string", "double","double","double", "string", "double", "double"];
varNames = ["sample", "time", "pixeldff", "wholemaskdff", "dish_cell", "fp#", "replicate#"];
T = table('Size',sz,'VariableTypes',varTypes,'VariableNames',varNames);




for f=1:numel(files)
    data= bfopen(fullfile(path,files{f})); %this reads in the image
    stack=data{1,1};
    [j k]= size(stack);
    stack_b=stack;
    [m n]=size(stack_b{1,1});
    f0=zeros(m, n, length(beforeframes));
    for a=1:length(beforeframes)
    %%%%take average of before glut frames
        currframe=beforeframes(a);
        f0(:,:,a)=stack_b{currframe,1};
    end
    f0mean=mean(f0,3);
    
    %%take average of all frames to make mask!
    stackonly=zeros(m,n,j);
    for a=1:j %this is to unpack cell array to a 3d matrix
        stackonly(:,:,a)=stack_b{a,1};
    end
    wholestackmean=mean(stackonly,3);
    
    %%make mask from average
    averagemask=edgeCannySegv2(wholestackmean, ff, dil);
    satmaskonfsat=wholestackmean.*averagemask;
    ind_nonzerosatmask=find(satmaskonfsat>0 & satmaskonfsat<255);
    before_sat=(f0mean).*averagemask;
    beforenonzero=find(before_sat>0 & before_sat<255);
    indforboth=intersect(ind_nonzerosatmask, beforenonzero);
    perc1low= quantile(satmaskonfsat(indforboth), 1-perckeep); 
   
        throwout1perc=zeros(m, n);
        for i=1:length(indforboth)
            ind=indforboth(i);
            curval=averagemask(ind);
            throwout1perc(ind)=curval;
        end
    
    ind_nodim=find(satmaskonfsat.*throwout1perc>perc1low);
        throwout1perc=zeros(m, n);
        for i=1:length(ind_nodim)
            ind=ind_nodim(i);
            curval=averagemask(ind);
            throwout1perc(ind)=curval;
        end

    times=([1:j].*timeint)-timeint;
    dish_cellmatch =regexp(files{f},"plate\d_cell\d",'match'); %%this for only one file
    %dish_cellmatch =regexp(files{f},"cell\d",'match');
    dish_cell=dish_cellmatch{1};
    fpmatch=regexp(files{f},"cell\d_(.*?)fp",'match');
    fp=str2double(fpmatch{1}(7:end-2));
    %replicatematch=regexp(files{f},"\d_red",'match');
    replicatematch=regexp(files{f},"fp_\d",'match');
    replicate=str2double(replicatematch{1}(4:end));
    samplematch=regexp(files{f},".+_plate",'match');
    %samplematch=regexp(files{f},".+_cell",'match');
    %sample=samplematch{1}(1:end-5);
    sample=samplematch{1}(1:end-6);
    
    
    
    for b=1:j
        tableindex=numframes*(f-1)+b;
        currtime=times(b);
        currreg=stack_b{b, 1};
        before=f0mean.*throwout1perc;
        curr_seg=double(currreg).*throwout1perc;
        ind_nonzero=find(throwout1perc>0);
        currdffmat=pixelDFF(before, curr_seg, ind_nonzero);
        currdff=median(currdffmat(ind_nonzero)); %median pixel dff
        wholemask=(mean(curr_seg(ind_nonzero))/mean(before(ind_nonzero)))-1;
        T(tableindex,:)={sample, currtime, currdff, wholemask, dish_cell, fp, replicate};
    end

    currtitle=files{f};
    imwrite(uint8(throwout1perc.*255), strcat(selpath, "/", currtitle(1:end-4), "mask.tif"), 'tiff'); 
    fprintf('\n Image %d analysis done', f)

end
T = T(T.("fp#") ~= 0, :);
writetable(T, strcat(selpath, "/", "results.csv"));

