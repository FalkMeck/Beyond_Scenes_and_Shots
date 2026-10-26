function[] = FaceDetection()

clear; clc;

%% =========================

baseDir = ('...\FrameStimuli_cropped');
outDirRoot = '...\Analyze_feature\faceDetector_20260722_testing';

if ~exist(outDirRoot, 'dir')
    mkdir(outDirRoot);
end

conditions = {
    "Scene_4s"
    "Shot_4s"
    "Scene_12s"
    "Shot_12s"
    "Scene_36s"
    "Shot_36s"
    };

% for sigmoid wight
steepness = 12;
midpoint = 0.3; 

%% =========================
% FACE DETECTOR

dectector = faceDetector('large-network','InputSize',[424,1017]);

%% =========================
% LOOP OVER CONDITIONS

nRows = 6*648;

output_table = table(...
    cell(nRows,1), ...
    cell(nRows,1), ...
    cell(nRows,1), ...
    zeros(nRows,1), ...
    zeros(nRows,1), ...
    zeros(nRows,1), ...
    'VariableNames', {'Condition','trial','img','face_ratio_raw', ...
                      'face_ratio_weighted','face_ratio_weeighted_sigmoid'});

m = 1;

for c = 1:length(conditions)
    
    condName = conditions{c};

    folder = fullfile(baseDir, condName);
    
    files = dir(fullfile(folder, "*.png"));
    
    fprintf('Processing %s (%d images)\n', condName, length(files));
    % Store face ratios grouped by trial
    trialValues = struct();
    
%     trialSample = [0:54:length(files)];
%     trialSample = trialSample(2:end);
    %% LOOP OVER IMAGES
    
    for i = 1:length(files)
        
        disp(['Processing Img ', sprintf('%03d', i), ' ...']);

        fileName = files(i).name;
        img = imread(fullfile(folder, fileName));
        
        %% Keep original
        img_orig = img;
        
        %% Convert to L*a*b* and apply CLAHE only to brightness channel
        lab = rgb2lab(img);
        
        L = lab(:,:,1) / 100;   % MATLAB L is 0-100, adapts to 0-1
        
        % CLAHE equivalent
        L_enhanced = adapthisteq(L, ...
            'ClipLimit', 0.015, ...
            'NumTiles', [8 8]);
        
        lab(:,:,1) = L_enhanced * 100;
        
        img = lab2rgb(lab);
        
        % Convert back to uint8
        img = im2uint8(img);
        
        
        %% Denoising (similar to fastNlMeansDenoisingColored)
        img = imnlmfilt(img, ...
            'DegreeOfSmoothing', 10);
        
        
        %% Unsharp masking (similar to cv2.addWeighted)
        blur = imgaussfilt(img,3);
        
        img = im2uint8( ...
            mat2gray( ...
            1.2*double(img) - 0.2*double(blur) ...
            ));
        
        %% EXTRACT TRIAL ID
        
        parts = split(fileName, "_");
        trialID = parts{1};   % e.g., "trial01"


        %% FACE DETECTION
        
        [bboxes, scores, ~] = detect(dectector, img, Threshold=0.2);
        
        
        %% IMAGE AREA
        
        [h, w, ~] = size(img);
        imgArea = h * w;
        
        %% FACE AREA COMPUTATION
        
        totalFaceArea = 0;
        totalFaceArea_weighted = 0;
        totalFaceArea_weighted_sigmoid = 0;
        
        for b = 1:size(bboxes,1)
            totalFaceArea = totalFaceArea + ...
                bboxes(b,3) * bboxes(b,4);
            
            totalFaceArea_weighted = totalFaceArea_weighted + ...
                bboxes(b,3) * bboxes(b,4)*scores(b);
            
            sig_score = 1 ./ (1 + exp(-steepness * (scores(b) - midpoint)));
            
            totalFaceArea_weighted_sigmoid = totalFaceArea_weighted_sigmoid + ...
                bboxes(b,3) * bboxes(b,4)*sig_score;
        end
        
        faceRatio = totalFaceArea / imgArea;
        faceRatio_weighted = totalFaceArea_weighted / imgArea;
        faceRatio_weighted_sigmoid = totalFaceArea_weighted_sigmoid / imgArea;

        %% -------------------------
        % STORE by image in Table
        output_table.Condition{m} = conditions{c};
        output_table.trial{m} = trialID;
        output_table.img{m} = fileName;
        output_table.face_ratio_raw(m) = faceRatio;
        output_table.face_ratio_weighted(m) = faceRatio_weighted;
        output_table.face_ratio_weeighted_sigmoid(m) = faceRatio_weighted_sigmoid;
        m = m+1;
        
        
        %% STORE BY Trial
        
        if ~isfield(trialValues, trialID)
            trialValues.(trialID).faceRatio = [];
            trialValues.(trialID).faceRatio_weighted = [];
            trialValues.(trialID).faceRatio_weighted_sigmoid = [];
        end
        
        trialValues.(trialID).faceRatio = [trialValues.(trialID).faceRatio; faceRatio];
        trialValues.(trialID).faceRatio_weighted = [trialValues.(trialID).faceRatio_weighted; faceRatio_weighted];
        trialValues.(trialID).faceRatio_weighted_sigmoid = [trialValues.(trialID).faceRatio_weighted_sigmoid; faceRatio_weighted_sigmoid];
        
        


        %% ---------------------------
        % SAVE ALL IMAGE
% 
%         % output Dir
%         outDir = fullfile(outDirRoot, condName);
%         if ~exist(outDir, 'dir')
%             mkdir(outDir);
%         end
% %         
%          detectedImg = insertObjectAnnotation(img_orig,"rectangle",bboxes,scores);
%          figure;
%          imshow(detectedImg);
%         %
%         % saveas(gcf,fullfile(outDir, fileName));
% 
%          imwrite(detectedImg, fullfile(outDir, fileName));
        
    end
    
    %% AVERAGE PER TRIAL
    
    trialNames = fieldnames(trialValues);
    
    trialMean = zeros(length(trialNames),3);
    
    for t = 1:length(trialNames)
        
        vals = trialValues.(trialNames{t}).faceRatio;
        trialMean(t,1) = mean(vals);

        vals = trialValues.(trialNames{t}).faceRatio_weighted;
        trialMean(t,2) = mean(vals);

        vals = trialValues.(trialNames{t}).faceRatio_weighted_sigmoid;
        trialMean(t,3) = mean(vals);
        
    end
    
    %% STORE CONDITION RESULTS
    
    allResults.(condName).trialNames = trialNames;
    allResults.(condName).facePM = trialMean;
    
end

save(fullfile(outDirRoot, 'allResults.mat'), 'allResults');
writetable(output_table, fullfile(outDirRoot,'faceDetect_output.csv'));
end
