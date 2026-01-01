[files, path] = uigetfile('.tif','Select All Image Files', 'MultiSelect','on');
selpath=uigetdir("~/Documents/");
perckeep=0.25;
combtable=table();
for f = 1:numel(files)
    currtitle=files{f};
    data=bfopen(fullfile(path, files{f}));
    stack=data{1,1};
    versionmatch=regexp(currtitle,"V(.*?)-",'match');
    version=versionmatch{1}(1:end-1);
    dyematch=regexp(currtitle,"V(.*?)_JF(.*?)_e",'match');
    dye=dyematch{1}(end-6:end-2);
    typematch=regexp(currtitle,"_e(.*?)_\d",'match');
    type=typematch{1}(2:end-2);
    repmatch=regexp(currtitle,"\d_ch00",'match');
    rep=repmatch{1}(1:end-5);
    %[satmaskdff, throwout30perc] = titrationstableanal(stack, framebefore1, framebefore2, 0.4);
    %[satmaskdff, throwout30perc] = refinedmaskdff_satpixels(stack, framebefore1, framebefore2, 0.4);
    [meanf_norm, meanf, throwout1perc, sat_mask] = spectrum_refinedmask(stack, perckeep);
    final=[meanf_norm meanf];
    [m n]=size(final);
    cellArray = repmat({version, dye, type, rep}, m, 1);
    wavelengthnum = num2cell(1:m)';
    data=[wavelengthnum,cellArray, num2cell(final)];
    currtable=cell2table(data, 'VariableNames', {'Wavelengthnum', 'Version', 'Dye', 'Type', 'Rep', 'meanf_norm', 'meanf'});
    %writematrix(final, strcat(selpath, "/", currtitle(1:end-4), ".csv"));
    imwrite(uint8(throwout1perc.*255), strcat(selpath, "/", currtitle(1:end-4), "mask.tif"), 'tiff'); 
    %imwrite(uint8(prerefinedmask.*255), strcat(selpath, "/", currtitle(1:end-4), "_premask.tif"), 'tiff'); 
    combtable=vertcat(combtable, currtable);
end
writetable(combtable, strcat(selpath, "/", "results.csv"));



