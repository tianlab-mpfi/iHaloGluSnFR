[files, path] = uigetfile('.tif','Select All Image Files', 'MultiSelect','on');
selpath = uigetdir("~/Documents/");
perckeep = 0.75;
combtable = table();


% Make sure "files" is a cell array
if ischar(files)
    files = {files};
end

% Get unique base IDs (everything before -pre/-post)
baseNames = regexprep(files, '-(pre|post)\.tif$', '');
uniqueSamples = unique(baseNames);

for s = 1:numel(uniqueSamples)
    baseID = uniqueSamples{s};

    % Find the actual pre and post filenames
    preIdx = find(strcmp(files, [baseID '-pre.tif']));
    postIdx = find(strcmp(files, [baseID '-post.tif']));

    if isempty(preIdx) || isempty(postIdx)
        warning('Missing pre or post file for %s, skipping...', baseID);
        continue
    end

    preFile = fullfile(path, files{preIdx});
    postFile = fullfile(path, files{postIdx});

    % Load pre
    preData = bfopen(preFile);
    preStack = preData{1,1};
    nFrames = size(preStack,1);

    % Load post
    postData = bfopen(postFile);
    postStack = postData{1,1};

    % Concatenate pre+post
    stack = [preStack; postStack];

    % Metadata extraction from baseID
    versionmatch = regexp(baseID, "(.*?)-", 'match');
    version = versionmatch{1}(1:end-1);

    dyematch = regexp(baseID, "-JF(.*)", 'match');
    dye = dyematch{1}(2:end);

    repmatch = regexp(baseID, "-dish(.*?)-", 'match');
    rep = repmatch{1}(2:end-1);

    power = "half power";

    % Run analysis once on combined stack
    [meanf_norm, meanf, throwout1perc, sat_mask] = spectrum_refinedmask(stack, perckeep);
    final = [meanf_norm meanf];

    % --- Build table with proper 2-D cell array ---
    m = size(final,1);

    % Wavelengthnum (resets for pre and post)
    wavelengthnum = [num2cell(1:nFrames)'; num2cell(1:nFrames)'];

    % Type column
    type = [repmat({"pre"}, nFrames, 1); repmat({"post"}, nFrames, 1)];

    % Metadata columns as cells
    versionCol = repmat({version}, m, 1);
    dyeCol = repmat({dye}, m, 1);
    repCol = repmat({rep}, m, 1);
    powerCol = repmat({power}, m, 1);

    % Numeric columns as cells
    meanf_normCell = num2cell(final(:,1));
    meanfCell = num2cell(final(:,2));

    % Combine all into one 2-D cell array
    data = [wavelengthnum, versionCol, dyeCol, type, repCol, powerCol, meanf_normCell, meanfCell];

    % Convert to table
    currtable = cell2table(data, 'VariableNames', ...
        {'Wavelengthnum','Version','Dye','Type','Rep','power','meanf_norm','meanf'});

    % Save mask for combined pre+post
    imwrite(uint8(throwout1perc.*255), fullfile(selpath, [baseID '_mask.tif']), 'tiff'); 

    % Append to combined table
    combtable = vertcat(combtable, currtable);
end

writetable(combtable, strcat(selpath, "/", "results.csv"));



