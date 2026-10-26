%% Create ROI Maps and Extract all data for Modelling

% in preparation for this ROI extraction, we used MarsBaR to create ROIs
% from all the Clusters from the Scene > Shot contrast from the Base model
% that included regressors (mini blocks of 4,12,36 second duration) for
% scenes and shots, the contrast weight the effects of shot and scenes with
% +- 1/3 respectively
% the clusters are corrected at a cluster formung threshold of p < 0.001
% and an FDR corrected cluster shreshold of 55 voxels

function[] =  runWise_ROI_Maps_and_Extraction()

study_dir = '...\';
analysis_dir = fullfile(study_dir, '_runWise_Modulation');
spm_dir = '...';
addpath(genpath(spm_dir));
% Subject list
subjects = ['SHM_134']; % Add more by appending names in new line

start_i = 1;
number_subjects = size(subjects, 1);

models = {'Base','Luminance', 'Motion_Energy',...
    'VGG19_Low', 'VGG19_High', 'Character_Changes',...
    'Arousal_Mean', 'Face_Ratio', 'Word_Count'};


roiFolder = fullfile(analysis_dir, 'ROIs_Base_Scene_Shot');
roiLabels = {'L_LOS' 'R_LOS', 'L_pSTS','R_pSTS','L_aSTS','R_aSTS',...
    'L_Amygdala','R_ColS','R_cIPL','R_Precuneus','R_InfPreCS'};

roiFolderWS = fullfile(analysis_dir, 'ROIs_Base_Scene_Shot','ROIs_afterWS');
roiLabelsWS = {'L_Amygdala','L_aSTS','L_FuG', 'L_PHG', 'L_pMTG','L_pSTG',...
    'R_aSTS','R_cIPL','R_ColS','R_FuG','R_InfPreCS','R_LOC','R_LOTS','R_PreCUN','R_pSTS'};

% watershed paramters
smooth_sigma = 0.5;
small_basin_H = 0.5;

tic
make_cluster_ROIs();
split_clusters_watershed();

extract_RSS_maps()
extract_R2_F_maps()

% EXTRACT VOXELWISE
extract_voxels_ModelComp()
extract_voxels_SceneShot()
extract_voxels_PMeffect()

% SUMMARY
make_analysis_files()

toc

%% Make ROIS

    function[] = make_cluster_ROIs()
        % step 1 - GUI
        % 1. select the contrast you want to extract as ROIs
        % 2. set up the statistical thresholds to your liking
        % 3. MarsBaR ... ROI definition...Get SPM cluster(s) ... Write ROI(s) ... write all clusters
        % 4. Rename MarsBaR _roi.mat ROIs so they fit your labels
        
        % step 2 - make MarsBaR ROIs to nii
        % use t-map of Base contrast as reference space
        space_for_roi = spm_vol(fullfile(study_dir,'runWise_Second_Level','Model_Base','Contrast_ShotvsScene','spmT_0001.nii'));
        
        for i = 1:numel(roiLabels)
            roiFile = dir(fullfile(roiFolder,[roiLabels{i},'_Base*']));
            roiPath = fullfile(roiFolder, roiFile.name);
            
            outName = [roiFolder, filesep, 'roi_',roiLabels{i},'.nii'];
            mars_rois2img(roiPath, outName,space_for_roi);
            
        end
        
    end

%% Split clusters in to local cluster - Watershed

    function[] = split_clusters_watershed()
        spmT = spm_read_vols(spm_vol(fullfile(study_dir,'runWise_Second_Level','Model_Base','Contrast_ShotvsScene','spmT_0001.nii')));
        
        for i = 1:numel(roiLabels)
            
            roiFile = spm_vol(fullfile(roiFolder, ['roi_' roiLabels{i} '.nii']));
            roi = spm_read_vols(roiFile);
            
            % --- clean cluster inside ROI ---
            cluster = spmT .* roi;
            
            % Smoothing: makes small basins less problemetic
            cluster = imgaussfilt3(cluster,smooth_sigma);   % sigma = 0.5 voxel, trial and error
            
            % avoid artificial barriers (Inf can break watershed topology)
            cluster(roi == 0) = min(cluster(roi ~= 0), [], 'all') - 1;
            
            % watershed works better on inverted signal (peaks -> basins)
            cluster_ws = -cluster;
            
            % ignore small basins
            cluster_ws = imhmin(cluster_ws,small_basin_H); % 0.5 threshold, also trial and error
            
            L = watershed(cluster_ws);
            
            % mask outside ROI
            L(roi == 0) = 0;
            
            % --- correct grid for isosurface (MESHGRID format) ---
            [x, y, z] = meshgrid(1:size(L,2), ...
                1:size(L,1), ...
                1:size(L,3));
            
            figure; hold on
            
            % plot all watershed regions (optional but robust)
            labels = unique(L);
            labels(labels == 0) = [];
            
            for k = 1:numel(labels)
                fv = isosurface(x, y, z, L == labels(k), 0.5);
                
                if ~isempty(fv.vertices)
                    p = patch(fv);
                    isonormals(x, y, z, L == labels(k), p)
                    set(p, 'FaceColor', rand(1,3), 'EdgeColor', 'none')
                end
            end
            
            axis equal
            title(['Watershed segmented ROI: ' roiLabels{i}])
            xlabel('X'); ylabel('Y'); zlabel('Z')
            camlight; lighting gouraud
            hold off
            
            if numel(labels) == 1
                disp([roiLabels{i}, ' is only one cluster.']);
                disp('No new Export!');
            else
                disp([roiLabels{i}, ' has ',sprintf('%02d',numel(labels)),' clusters']);
                for k = 1:numel(labels)
                    sub_cluster = L == k;
                    disp([roiLabels{i},': Cluster ', sprintf('%02d',k), ', ', sprintf('%03d',nnz(sub_cluster)), ' voxels']);
                    
                    V_out = roiFile;
                    V_out.fname = fullfile(roiFolder, ['roi_', roiLabels{i},'_WS',sprintf('%02d',k),'_',sprintf('%03d',nnz(sub_cluster)),'vox.nii']);
                    V_out.dt = [16, 0]; % Sets output to float32
                    spm_write_vol(V_out, sub_cluster);
                end
            end
        end
    end

%% Extract RSS Maps for all Models
    function [] = extract_RSS_maps()
        % using the ResMs.nii from each model to extract the RSS from both the
        % Base and the Add-One-PM models
        
        outRSS = fullfile(analysis_dir, 'RSSmaps');
        if ~exist(outRSS, 'dir')
            mkdir(outRSS);
        end
        
        for m = 1:numel(models)
            disp(['Create RSS maps for Model: ', models{m}]);
            
            outRSS_model = fullfile(outRSS, ['Model_', models{m}]);
            if ~exist(outRSS_model, 'dir')
                mkdir(outRSS_model);
            end
            
            for i = start_i:number_subjects
                subj_id = subjects(i,:);
                fprintf('Processing subject: %s\n', subj_id);
                
                % Paths
                model_dir = fullfile(study_dir, subj_id, ['Model_runWise_',models{m}]);
                
                % Load residual variance images
                V_res = spm_vol(fullfile(model_dir, 'ResMS.nii'));
                res = spm_read_vols(V_res);
                
                % Load degrees of freedom
                SPM = load(fullfile(model_dir, 'SPM.mat'));
                df = SPM.SPM.xX.erdf;
                
                % Compute RSS images
                RSS = res * df;
                
                % Write RSS map
                V_out = V_res;
                V_out.fname = fullfile(outRSS_model, [subj_id '_RSS_',models{m},'.nii']);
                spm_write_vol(V_out, RSS);
                disp(['DONE: ', num2str(i), '/', num2str(number_subjects)]);
            end
        end
    end

%% Extract approximate R^2 Maps and F-maps for comapring Base vs. respective Add-one-models
    function [] = extract_R2_F_maps()
        
        % using the ResMs.nii from each model to extract the RSS from both the
        % Base and the Add-One-PM models
        
        outR2 = fullfile(analysis_dir, 'R2maps');
        if ~exist(outR2, 'dir')
            mkdir(outR2);
        end
        
        outF = fullfile(analysis_dir, 'Fmaps');
        if ~exist(outF, 'dir')
            mkdir(outF);
        end

        for m = 2:numel(models)
            disp(['Create R2 and F maps for comparinf Base Model to Model: ', models{m}])
            
            outR2_model = fullfile(outR2, ['Model_', models{m}]);
            if ~exist(outR2_model, 'dir')
                mkdir(outR2_model);
            end
            
            outF_model = fullfile(outF, ['Model_', models{m}]);
            if ~exist(outF_model, 'dir')
                mkdir(outF_model);
            end
            
            
            for i = start_i:number_subjects
                subj_id = strtrim(subjects(i,:));
                fprintf('Processing subject: %s\n', subj_id);
                
                % Paths
                modelbase_dir = fullfile(study_dir , subj_id, ['Model_runWise_',models{1}]);
                modeladd_dir = fullfile(study_dir , subj_id, ['Model_runWise_',models{m}]);
                
                % Load residual variance images
                V_resbase = spm_vol(fullfile(modelbase_dir, 'ResMS.nii'));
                V_resadd = spm_vol(fullfile(modeladd_dir, 'ResMS.nii'));
                resbase = spm_read_vols(V_resbase);
                resadd = spm_read_vols(V_resadd);
                
                % Load degrees of freedom
                SPMbase = load(fullfile(modelbase_dir, 'SPM.mat'));
                SPMadd = load(fullfile(modeladd_dir, 'SPM.mat'));
                dfbase = SPMbase.SPM.xX.erdf;
                dfadd = SPMadd.SPM.xX.erdf;
                
                % Compute RSS images
                RSSbase = resbase * dfbase;
                RSSadd = resadd * dfadd;
                
                % Compute R² voxel-wise
                delta_R2 = (RSSbase - RSSadd) ./ RSSbase;
                
                % Clip and clean invalid values
                delta_R2(~isfinite(delta_R2)) = 0;
                delta_R2(delta_R2 < 0) = 0;  % Prevent negative values (numerical noise)
                
                % Write R² map
                V_out = V_resbase;
                V_out.fname = fullfile(outR2_model, [subj_id,'_DeltaR2_',models{m},'_Corrected.nii']);
                spm_write_vol(V_out, delta_R2);
                
                % Compute F-map voxel-wise correcting negative differences
                numerator = RSSbase - RSSadd;
                numerator(numerator < 0) = 0;  % Enforce model comparison assumption
                F_map = (numerator / (dfbase - dfadd)) ./ (RSSadd / dfadd);
                
                % Handle invalid values
                F_map(~isfinite(F_map)) = 0;
                
                % Write result
                V_out = V_resbase;
                V_out.fname = fullfile(outF_model, [subj_id,'_Fmap_',models{m},'_corrected.nii']);
                spm_write_vol(V_out, F_map);
                disp(['DONE: ', num2str(i), '/', num2str(number_subjects)]);
            end
        end
    end


%% Step 2: extract data

%% Model comparion values: RSS, R², F
    function[] = extract_voxels_ModelComp()
        
        roiCont = dir(roiFolderWS);
        roiNames = {roiCont.name};
        roiNames = roiNames(contains(roiNames, strcat('roi_',roiLabelsWS)));
        
        roiPaths = strcat(roiFolderWS, filesep, roiNames)';
        
        outRSS = fullfile(analysis_dir, 'RSSmaps');
        outR2 = fullfile(analysis_dir, 'R2maps');
        outF = fullfile(analysis_dir, 'Fmaps');
        
        outModelComp = fullfile(analysis_dir, 'Model_comp_vox');
        if ~exist(outModelComp,'dir')
            mkdir(outModelComp)
        end
        
        RSSlabel = strcat('RSS_',models);
        R2label = strcat('R2_',models(2:end));
        Flabel = strcat('F_',models(2:end));
        modelCompLabel = [RSSlabel,R2label,Flabel];
        
        for r = 1:numel(roiLabelsWS)
            
            disp(['Extracting RSS, R^2 and F from ROI: ', roiLabelsWS{r}]);
            
            Y = spm_read_vols(spm_vol(roiPaths{r}),1); % read ROi mask imgage
            indx = find(Y >0); % get coordiantes of included voxels
            [x,y,z] = ind2sub(size(Y),indx);
            XYZ = [x y z]'; % write in vector
            
            for i = start_i:number_subjects
                disp(['Subject: ', subjects(i,:)]);
                RSSimages = strcat(outRSS, filesep, 'Model_', models, filesep, subjects(i,:), '_RSS_',models,'.nii')';
                
                R2images = strcat(outR2, filesep, 'Model_', models(2:end), filesep, subjects(i,:), '_DeltaR2_',models(2:end),'_Corrected.nii')';
                
                Fimages = strcat(outF, filesep,'Model_', models(2:end), filesep, subjects(i,:), '_Fmap_',models(2:end),'_corrected.nii')';
                
                modelCompImgs = [RSSimages;R2images;Fimages];
                
                
                outTab = array2table(zeros(size(XYZ,2), numel(modelCompLabel)+3));
                outTab.Properties.VariableNames = [{'Subj','ROI','Voxel'},modelCompLabel];
                
                outTab.Subj = repmat({subjects(i,:)},size(XYZ,2),1);
                outTab.ROI = repmat(roiLabelsWS(r),size(XYZ,2),1);
                outTab.Voxel = num2cell(1:size(XYZ,2))';
                
                outVox = zeros(size(XYZ,2), numel(modelCompImgs));
                for j = 1:numel(modelCompImgs)
                    outVox(:,j) = spm_get_data(modelCompImgs(j),XYZ);
                end
                outTab(:,4:end) = num2cell(outVox);
                
                outName = [outModelComp, filesep, subjects(i,:), '_', roiLabelsWS{r},'_ModelComp.csv'];
                writetable(outTab,outName)
                
                disp(['Done: ', num2str(i),'/', num2str(number_subjects)]);
                
            end
        end
    end

%% Scene vs. Shot contrast

    function[] = extract_voxels_SceneShot()
        
        con = 4;
        outVar = {'Con_Scene_Shot_','T_Scene_Shot_', 'SE_Model_'};
        
        outConScSh = fullfile(analysis_dir, 'Con_Scene_Shot_vox');
        if ~exist(outConScSh,'dir')
            mkdir(outConScSh)
        end
        
        
        roiCont = dir(roiFolderWS);
        roiNames = {roiCont.name};
        roiNames = roiNames(contains(roiNames, strcat('roi_',roiLabelsWS)));
        
        roiPaths = strcat(roiFolderWS, filesep, roiNames)';
        
        for r = 1:numel(roiLabelsWS)
            
            disp(['Extracting Con Scene > Shot from ROI: ', roiLabelsWS{r}]);
            
            Y = spm_read_vols(spm_vol(roiPaths{r}),1); % read ROi mask imgage
            indx = find(Y >0); % get coordiantes of included voxels
            [x,y,z] = ind2sub(size(Y),indx);
            XYZ = [x y z]'; % write in vector
            
            for i = start_i:number_subjects
                disp(['Subject: ', subjects(i,:)]);
                outTab = array2table([repmat({subjects(i,:)},size(XYZ,2),1),...
                    repmat(roiLabelsWS(r),size(XYZ,2),1),...
                    num2cell(1:size(XYZ,2))']);
                outTab.Properties.VariableNames = {'Subj','ROI','Voxel'};
                
                for m = 1:numel(models)
                    disp(['Model: ', models{m}]);
                    
                    subDir = fullfile(study_dir, subjects(i,:), ['Model_runWise_',models{m}]);
                    SPM = load(fullfile(subDir, 'SPM.mat')); % load SPM.mat
                    
                    con_img = fullfile(subDir,SPM.SPM.xCon(con).Vcon.fname); % path to con image
                    t_img = fullfile(subDir,SPM.SPM.xCon(con).Vspm.fname); % path to spmT images
                    resid_img = fullfile(subDir,'ResMS.nii'); % path Resid
                    
                    
                    beta  = spm_get_data(con_img, XYZ); % betas
                    tvalues  = spm_get_data(t_img, XYZ); % t-values
                    ResMS = spm_get_data(resid_img, XYZ); % image of the residual variance estimate
                    Vc = SPM.SPM.xCon(con).c'*SPM.SPM.xX.Bcov*SPM.SPM.xCon(con).c; % SPM.xX.Bcov: variance-covariance matrix
                    SE = sqrt(ResMS*Vc);   % standard error
                    
                    varNames = strcat(outVar, models{m});
                    
                    outTab_model = array2table([beta',tvalues',SE']);
                    outTab_model.Properties.VariableNames = varNames;

                    outTab = [outTab,outTab_model];
                end
                
                outName = [outConScSh, filesep, subjects(i,:), '_', roiLabelsWS{r},'_ConScSh.csv'];
                writetable(outTab,outName)
                
                disp(['Done: ', num2str(i),'/', num2str(number_subjects)]);
            end
        end
    end

%% Parameters
    function[] = extract_voxels_PMeffect()
        
        con = 5;
        outVar = {'Con_PM_','T_PM_', 'SE_Model_'};
        
        outConPM = fullfile(analysis_dir, 'Con_PM_vox');
        if ~exist(outConPM,'dir')
            mkdir(outConPM)
        end
        
        roiCont = dir(roiFolderWS);
        roiNames = {roiCont.name};
        roiNames = roiNames(contains(roiNames, strcat('roi_',roiLabelsWS)));
        
        roiPaths = strcat(roiFolderWS, filesep, roiNames)';
        
        for r = 1:numel(roiLabelsWS)
            
            disp(['Extracting PM effect from ROI: ', roiLabelsWS{r}]);
            
            Y = spm_read_vols(spm_vol(roiPaths{r}),1); % read ROi mask imgage
            indx = find(Y >0); % get coordiantes of included voxels
            [x,y,z] = ind2sub(size(Y),indx);
            XYZ = [x y z]'; % write in vector
            
            for i = start_i:number_subjects
                disp(['Subject: ', subjects(i,:)]);
                outTab = array2table([repmat({subjects(i,:)},size(XYZ,2),1),...
                    repmat(roiLabelsWS(r),size(XYZ,2),1),...
                    num2cell(1:size(XYZ,2))']);
                outTab.Properties.VariableNames = {'Subj','ROI','Voxel'};
                
                for m = 2:numel(models)
                    disp(['Model: ', models{m}]);
                    
                    
                    
                    subDir = fullfile(study_dir, subjects(i,:), ['Model_runWise_',models{m}]);
                    SPM = load(fullfile(subDir, 'SPM.mat')); % load SPM.mat
                    
                    con_img = fullfile(subDir,SPM.SPM.xCon(con).Vcon.fname); % path to con image
                    t_img = fullfile(subDir,SPM.SPM.xCon(con).Vspm.fname); % path to spmT images
                    resid_img = fullfile(subDir,'ResMS.nii'); % path Resid
                                        
                    beta  = spm_get_data(con_img, XYZ); % betas
                    tvalues  = spm_get_data(t_img, XYZ); % t-values
                    ResMS = spm_get_data(resid_img, XYZ); % image of the residual variance estimate
                    Vc = SPM.SPM.xCon(con).c'*SPM.SPM.xX.Bcov*SPM.SPM.xCon(con).c; % SPM.xX.Bcov: variance-covariance matrix
                    SE = sqrt(ResMS*Vc);   % standard error

                    varNames = strcat(outVar, models{m});
                    
                    outTab_model = array2table([beta',tvalues',SE']);
                    outTab_model.Properties.VariableNames = varNames;
                    
                    outTab = [outTab,outTab_model];
                end
                
                outName = [outConPM, filesep, subjects(i,:), '_', roiLabelsWS{r},'_ConPM.csv'];
                writetable(outTab,outName)
                
                disp(['Done: ', num2str(i),'/', num2str(number_subjects)]);
            end
        end
    end


%% Make analysis files

    function[] = make_analysis_files()
        
        CompFolder = {'Model_comp_vox';'Con_Scene_Shot_vox';'Con_PM_vox'};
        
        for c = 1:numel(CompFolder)
            disp(['Comparison: ', CompFolder{c}]);
            compPath = fullfile(analysis_dir, CompFolder{c});
            compCont = dir(compPath);
            compFileNames = {compCont.name};
            for r = 1:numel(roiLabelsWS)
                disp(['ROI: ', roiLabelsWS{r}]);
                
                roiFileNames = compFileNames(contains(compFileNames, roiLabelsWS{r}));
                
                bigroi_table = [];
                nan_voxel = [];
                for i = start_i:number_subjects
                    disp(['Subject: ', subjects(i,:)]);
                    inFile = roiFileNames{contains(roiFileNames, subjects(i,:))};
                    tabi = readtable(fullfile(compPath,inFile));
                    
                    nan_rows = any(ismissing(tabi(:,4:end)), 2);
                    nan_voxel_i = tabi.Voxel(nan_rows);
                    nan_voxel = [nan_voxel, nan_voxel_i];
                    
                    bigroi_table = [bigroi_table;tabi];
                    
                    disp(['DONE: ',num2str(i),'/',num2str(number_subjects)]);
                end
                
                if ~isempty(nan_voxel)
                    
                    nan_voxel_uni = unique(nan_voxel);
                    
                    disp([roiLabelsWS{r},' has ', num2str(length(nan_voxel_uni)),' NaN voxels!']);
                    bigroi_table(ismember(bigroi_table.Voxel, nan_voxel_uni), :) = [];
                    
                else
                    disp([roiLabelsWS{r},' has no NaNs!']);
                end
                
                outpath = fullfile(analysis_dir, [CompFolder{c},'_', roiLabelsWS{r},'_allSubj.csv']);
                writetable(bigroi_table, outpath);
                
                disp('DONE');
            end
            disp('DONE');
        end
    end

end