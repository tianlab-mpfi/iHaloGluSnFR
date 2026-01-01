framebefore1=1;
framebefore2=3;
[files, path] = uigetfile('.tif','Select All Image Files', 'MultiSelect','on');
selpath=uigetdir("~/Documents/");
perckeep=0.25

sz = [numel(files) 9];
varTypes = ["string", "string", "string", "double","double","double","double","double","double",];
varNames = ["origname","sample","dye", "mean_pre_cit", "mean_post_cit", "mean_pre_red", "mean_post_red", "mean_pre_ratio", "mean_post_ratio"];
output = table('Size',sz,'VariableTypes',varTypes,'VariableNames',varNames);

for f = 1:numel(files)
    currtitle=files{f};
    output.origname(f)=currtitle;
    output.sample(f)=regexp(currtitle, '(V[^_]*)', 'match');
    output.dye(f)=regexp(currtitle, '(JF[^_]*)', 'match');
    data=bfopen(fullfile(path, files{f}));
    stack=data{1,1};
    [j k]=size(stack);
    [m n]=size(stack{1,1});
    stack3d = zeros(m, n, j, 'uint8');
    for i=1:j
        stack3d(:,:,i)=stack{i,1};
    end
    green = stack3d(:,:,1:2:end);
    red = stack3d(:,:,2:2:end);

    before_green = mean(green(:,:,1:3), 3);
    post_green = mean(green(:,:,end-2:end), 3);
    before_red = mean(red(:,:,1:3), 3);
    post_red = mean(red(:,:,end-2:end), 3);

    sat_mask=edgeCannySegv2(post_red, 1.4, 4);
    sat=255; %for uint8
    satmaskonfsat=post_red.*sat_mask;
    
    ind_nonzerosatmask=find(satmaskonfsat>0 & satmaskonfsat<sat);
    before_sat=(before_red).*sat_mask;
    beforenonzero=find(before_sat>0 & before_sat<sat);
    %beforenonzero=find(before_sat<sat);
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
    imwrite(uint8(throwout1perc.*255), strcat(selpath, "/", currtitle(1:end-4), "mask.tif"), 'tiff'); 

    indmask=find(throwout1perc>0);
    output.mean_pre_cit(f)= mean(before_green(indmask));
    output.mean_post_cit(f)= mean(post_green(indmask));
    output.mean_pre_red(f)= mean(before_red(indmask));
    output.mean_post_red(f)=mean(post_red(indmask));
    output.mean_pre_ratio(f)= mean(before_red(indmask))/mean(before_green(indmask));
    output.mean_post_ratio(f)= mean(post_red(indmask))/mean(post_green(indmask));
end

    writetable(output, strcat(selpath, "/", "outputcit3.csv"));

    %imwrite(uint8(prerefinedmask.*255), strcat(selpath, "/", currtitle(1:end-4), "_premask.tif"), 'tiff'); 



