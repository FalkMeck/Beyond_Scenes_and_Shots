%% PREPROCESSING MOVIE-HINTS

function[] = runWise_Modelling_Movie_HINTS()
spm_dir = '...\'; % complete spm12 folder with backslash at the end
addpath(genpath(spm_dir));
spm('defaults', 'FMRI');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% General Settings
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
study_dir = '...\';
pm_dir = '...\Analyze_Features';

%SUBJECTS
subjects = ['SHM_134']; % Add more by appending names in new line

number_subjects = size(subjects, 1);
start_i = 1;

TR = 1.5;                                                                     % enter Repetition Time
number_slices = 63;                                                         % enter number of slices
ref_slice = 1;
images2exclude = 2;
HPfilter = 160;

%for multiband slice_time and reference will be calculated in the slice
%timing step

logCols = {'ID','block','trial_block','trial_total','image','hierarchy','duration',...
    'onset_ms','number_scan','time_scan','img_duration','place','time','location',...
    'arousal_mean','number_people','duration_ratio'};

parametricModulators = {'Base','Luminance', 'Motion_Energy',...
    'VGG19_Low', 'VGG19_High', 'Character_Changes',...
    'Arousal_Mean', 'Face_Ratio', 'Word_Count'};


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Preprocessing Steps
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tic
% REGRESSION
for p = 1:numel(parametricModulators)
    get_onset_corrected(parametricModulators{p});
    model_specification(parametricModulators{p});
    model_estimation(parametricModulators{p});
    calculatecontrasts(parametricModulators{p});
    second_level_ScSh(parametricModulators{p});
    if p > 1
        second_level_Param(parametricModulators{p});
    end
end

%
toc

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% Extract onset Information from logfiles

    function[] = get_onset_corrected(PM)
        % load parmetric modulator file
        disp(PM);
        
        trial_info = readtable(fullfile(pm_dir, 'trial_info_all.csv'));
         
        for i = start_i:number_subjects
            disp('Get onset information for: ')
            disp(subjects(i,:))
            % Load logfile
            behav_file = fullfile(study_dir,subjects(i,:),'Behaviour', [subjects(i,:),'*.txt']);
            logfile = dir(behav_file);
            logfile_path = fullfile(logfile.folder, logfile.name);
            behav_dir = fullfile(study_dir, subjects(i,:),'Behaviour');
            runs = load(fullfile(behav_dir, [subjects(i,:),'_blockorder.mat']));
            
            design_dir = fullfile(study_dir, subjects(i,:),'Design');
            for f = 1:numel(runs.order)
                if ~exist(fullfile(design_dir,runs.order{f}),'dir')
                    mkdir(fullfile(design_dir,runs.order{f}));
                end
                
                opts = detectImportOptions(logfile_path, 'Delimiter', '\t');
                T = readtable(logfile_path, opts); T.Properties.VariableNames = logCols;
                
                onsetData = readmatrix(logfile_path, ...
                    delimitedTextImportOptions('DataLines',[2,Inf]),'OutputType', 'string'); % read logfile in a form, so onsets are also read
                onsets_block = onsetData(startsWith(onsetData, 'trigger'));
                trigger_pres = regexp(onsets_block, '(?<=nr\s)\d+', 'match'); % Numbers after "nr"
                time_pres = regexp(onsets_block, '(?<=at\s)\d+', 'match'); % Numbers after "at"
                trigger_pres = str2double([trigger_pres{:}]);
                time_pres = str2double([time_pres{:}]);
                onsets_block = [trigger_pres',time_pres'];
                onsets_blockstart = onsets_block(1:2:end,:);
                
                subData = T(startsWith(T.image, 'trial'),:);
                subData_Con = subData(contains(subData.block,runs.order{f}),:);
                subData_Con = subData_Con(contains(subData_Con.image, '0001.png'),:); % first shot or scene
                
                subData_Con.onset_corrected = ...
                    (subData_Con.onset_ms(:)-onsets_blockstart(f,2)...
                    -(images2exclude*TR*1000))/... % - 2 additional TR, correct for the removing of two images!
                    1000; % correct the time with respect of the block start in secs
                subData_Con.names=strcat('onset_', subData_Con.block);
                onsets = {subData_Con.onset_corrected};
                durations = {subData_Con.duration};
                names = subData_Con.names(1);
                
                if strcmp(PM, 'Base')
                    savingpath= fullfile (design_dir,runs.order{f});
                    save(fullfile(savingpath, [subjects(i,:),'_onset_',PM,'.mat']),'onsets', 'durations', 'names');
                else
                    % Parametric modulator
                    cond = strsplit(runs.order{f},'_');
                    hier = cond{1};
                    dur = str2double(cond{2}(1:end-1));
                    block_info = trial_info.(PM)(contains(trial_info.hierarchy,hier) & ...
                        trial_info.duration == dur);
                    pmod_values = (block_info - mean(block_info))./std(block_info);
                    
                    disp([PM,': z-scaled mean: ', num2str(round(mean(pmod_values), 2)),...
                        '; z-scaled SD: ', num2str(round(std(pmod_values), 2))]);
                    
                    pmod(1).name{1} = PM;
                    pmod(1).param{1} = pmod_values;
                    pmod(1).poly{1} = 1;
                    
                    orth{1,1} = 0;
                    
                    savingpath= fullfile (design_dir,runs.order{f});
                    save(fullfile(savingpath, [subjects(i,:),'_onset_',PM,'.mat']),'onsets', 'durations', 'names', 'pmod', 'orth');
                end
            end
            disp(['Done: ', num2str(i),'/', num2str(number_subjects)]);
        end
        fprintf('Extraction:\n Done.\n')
    end

%% MODEL SPECIFICATION
    function [] = model_specification(PM)
        disp(['Specifying ',PM, 'Model'])
        for i = start_i:number_subjects
            tic
            disp('Model specification for:')
            disp(subjects(i,:))
            
            clear jobs;
            model_dir = fullfile(study_dir, subjects(i,:), ['Model_runWise_', PM]);
            if ~exist(model_dir, 'dir')
                mkdir(model_dir);
            end
            
            % define slice_times/slice_order and reference slice from dicom
            sliceTimes = load(fullfile(study_dir,subjects(i,:),'Behaviour', [subjects(i,:),'_slice_times.mat']));
            slice_times = sliceTimes.slice_times;
            [~,slice_order] = sort(slice_times);
            
            jobs{1}.spm.stats{1}.fmri_spec.timing.units = 'secs';
            jobs{1}.spm.stats{1}.fmri_spec.timing.RT = TR;
            jobs{1}.spm.stats{1}.fmri_spec.timing.fmri_t = number_slices;
            jobs{1}.spm.stats{1}.fmri_spec.timing.fmri_t0 = find(slice_order == ref_slice);
            jobs{1}.spm.stats{1}.fmri_spec.bases.hrf.derivs = [0 0];            % Canonical HRF, ohne time und dispersion derivative: sonst [1 0] oder [1 1]
            jobs{1}.spm.stats{1}.fmri_spec.cvi = 'AR(1)'; % FAST only for TR < 1.4 better
            jobs{1}.spm.stats{1}.fmri_spec.dir = {model_dir};
            jobs{1}.spm.stats{1}.fmri_spec.global = 'None';
            jobs{1}.spm.stats{1}.fmri_spec.mthresh = 0.8;
            jobs{1}.spm.stats{1}.fmri_spec.mask = {''};
            %jobs{1}.spm.stats{1}.fmri_spec.mask = {%%ADD GM MASK IF NECESSARY};
            jobs{1}.spm.stats{1}.fmri_spec.volt = 1;
            
            runs = load(fullfile(study_dir,subjects(i,:),'Behaviour', [subjects(i,:),'_blockorder.mat']));
            epi_root = fullfile(study_dir, subjects(i,:), 'Epis');
            onset_root= fullfile(study_dir,subjects(i,:),'Design');
            for f = 1:numel(runs.order)
                epi_dir = fullfile(epi_root,runs.order{f});
                onset_dir= fullfile(onset_root,runs.order{f});
                [model_files, ~] = spm_select('FPList', epi_dir, '^swa.*\.nii');  % prefix der vorverarbeiteten EPIS eingeben
                [movement_reg , ~]= spm_select('FPList', epi_dir, '^rp.*\.txt');
                [onsets , ~]= spm_select('FPList', onset_dir, [subjects(i,:),'_onset_',PM,'.mat']);
                
                jobs{1}.spm.stats{1}.fmri_spec.sess(f).scans = cellstr(model_files);
                %jobs{1}.spm.stats{1}.fmri_spec.sess(f).cond = struct('name', {}, 'onset', {}, 'duration', {}, 'tmod', {}, 'pmod', {}, 'orth', {});
                jobs{1}.spm.stats{1}.fmri_spec.sess(f).multi = {onsets};
                jobs{1}.spm.stats{1}.fmri_spec.sess(f).multi_reg = {movement_reg};
                jobs{1}.spm.stats{1}.fmri_spec.sess(f).hpf = HPfilter;
            end
            
            spm_jobman('run',jobs)
            
            copyfile(fullfile(model_dir,'SPM.mat'),...
                fullfile(model_dir,'SPM.model'))
            
            clear jobs
        end
        
        disp('Model especification: DONE ')
        toc
    end


%% Model estimation
%==========================================================================
    function [] = model_estimation(PM)
        disp(['Specifying ',PM, 'Model'])
        for i = start_i:number_subjects
            tic
            disp('Model estimation for:')
            disp(subjects(i,:))
            
            clear jobs;
            model_dir = fullfile(study_dir, subjects(i,:), ['Model_runWise_', PM]);
            
            jobs{1}.spm.stats{1}.fmri_est.method.Classical = 1;
            jobs{1}.spm.stats{1}.fmri_est.write_residuals = 0;
            jobs{1}.spm.stats{1}.fmri_est.spmmat = {fullfile(model_dir,'SPM.mat')};
            
            spm_jobman('run',jobs)
            copyfile(fullfile(model_dir,'SPM.mat'),...
                fullfile(model_dir,'SPM.estmodel'))
            clear jobs
            
            disp('Model estimation: DONE')
            toc
        end
    end

%% Calculate contrasts
%==========================================================================
    function [] = calculatecontrasts(PM)
        disp(['Contrasts for ',PM, 'Model'])
        for i = start_i:number_subjects
            
            tic
            
            disp('Calculating contrasts for subject: ')
            disp(subjects(i,:))
            
            clear jobs;
            model_dir = fullfile(study_dir, subjects(i,:), ['Model_runWise_', PM]);
            
            runs = load(fullfile(study_dir,subjects(i,:),'Behaviour', [subjects(i,:),'_blockorder.mat']));
            k = size(runs.order, 1);
            jobs{1}.spm.stats{1}.con.spmmat = {fullfile(model_dir, 'SPM.mat')};
            jobs{1}.spm.stats{1}.con.delete = 1;  % Should previous contrasts in the folder be overwritten? 0 = no, 1 = yes
            param = 1; % was previously set to 1, changed because Canonical HRF is 0/0
            
            if strcmp(PM, 'Base')
                nCond = k*(1*param + 6) + k;% Number of regressors in the model (incl. movement parameters!)
                num_regressors = 1+6; %reg +condition
            else
                nCond = k*(2*param + 6) + k;% Number of regressors in the model (incl. movement parameters!)#
                num_regressors = 2+6; %reg +condition
            end
            
            %  Define the individual conditions in the correct order here      % a= position*param +1;
            Sh4_pos = find(strcmp(runs.order, 'Shot_4s'));
            Sh12_pos = find(strcmp(runs.order, 'Shot_12s'));
            Sh36_pos = find(strcmp(runs.order, 'Shot_36s'));
            Sc4_pos = find(strcmp(runs.order, 'Scene_4s'));
            Sc12_pos = find(strcmp(runs.order, 'Scene_12s'));
            Sc36_pos = find(strcmp(runs.order, 'Scene_36s'));
            
            % Define the number of regressors per condition
            
            
            % Compute final positions considering the regressor shift
            Sh4 = (Sh4_pos - 1) * num_regressors + 1;
            Sh12 = (Sh12_pos - 1) * num_regressors + 1;
            Sh36 = (Sh36_pos - 1) * num_regressors + 1;
            Sc4 = (Sc4_pos - 1) * num_regressors + 1;
            Sc12 = (Sc12_pos - 1) * num_regressors + 1;
            Sc36 = (Sc36_pos - 1) * num_regressors + 1;
            
            % Contrast definition
            
            % Shot
            convec = zeros(1, nCond);
            convec([Sh4,Sh12,Sh36]) = 1;
            jobs{1}.spm.stats{1}.con.consess{1}.tcon.name = 'Shot';
            jobs{1}.spm.stats{1}.con.consess{1}.tcon.weights = convec;
            
            % Scene
            convec = zeros(1, nCond);
            convec([Sc4,Sc12,Sc36]) = 1;
            jobs{1}.spm.stats{1}.con.consess{end+1}.tcon.name = 'Scene';
            jobs{1}.spm.stats{1}.con.consess{end}.tcon.weights = convec;
            
            % Shot > Scene
            convec = zeros(1, nCond);
            convec([Sh4,Sh12,Sh36]) = 1;
            convec([Sc4,Sc12,Sc36]) = -1;
            jobs{1}.spm.stats{1}.con.consess{end+1}.tcon.name = 'Shot>Scene';
            jobs{1}.spm.stats{1}.con.consess{end}.tcon.weights = convec;
            
            % Scene > Shot
            convec = zeros(1, nCond);
            convec([Sh4,Sh12,Sh36]) = -1;
            convec([Sc4,Sc12,Sc36]) = 1;
            jobs{1}.spm.stats{1}.con.consess{end+1}.tcon.name = 'Scene>Shot';
            jobs{1}.spm.stats{1}.con.consess{end}.tcon.weights = convec;
            
            if ~strcmp(PM, 'Base')
                % Parametric effect
                jobs{1}.spm.stats{1}.con.consess{end+1}.tcon.name = 'Parametric_Effect';
                jobs{1}.spm.stats{1}.con.consess{end}.tcon.weights = [0 1];
                jobs{1}.spm.stats{1}.con.consess{end}.tcon.sessrep = 'replsc';
            end
            
            % Run contrast job
            spm_jobman('run', jobs)
            copyfile(fullfile(model_dir, 'SPM.mat'), fullfile(model_dir, 'SPM.contrasts'))
            
            disp('Calculating contrasts: DONE ')
            toc
        end
    end

%% Second Level modelling
    function[] = second_level_ScSh(PM)
        
        disp(['Contrasts for ',PM, 'Model'])
        
        model_2nd = fullfile(study_dir, 'runWise_Second_Level', ['Model_',PM]);
        if ~exist(model_2nd,'dir')
            mkdir(model_2nd);
        end
        
        %% Specify 2nd-level
        
        
        % For each second level comparision we will create a seperate folder
        % that is named after the contrast
        conDir = fullfile(model_2nd, 'Contrast_ShotvsScene'); % define folder name %!!!!!!!
        if ~exist(conDir, 'dir')
            mkdir(conDir);
        end
        
        clear jobs;
        
        % This "conDir" will be the directory for the analysis in SPM
        jobs{1}.spm.stats.factorial_design.dir = {conDir};
        
        % Additionally, we need the correct con-Images of the first level contrasts
        % for which we want to calculate the second level model
        
        % Therefore, we need to go into the model folder of each subject
        % and select the con-Image with the appropriate number for the contrast
        % we fouc the second level analysis on (e.g., con_0001)
        
        frist_level_contrasts = cell(number_subjects,1);
        for k=1:number_subjects
            frist_level_contrasts{k} = fullfile(study_dir,subjects(k,:),['Model_runWise_', PM],'con_0004.nii,1'); % enter con_image number %!!!!!!!
        end
        % The paths to each con-Image are saved in the cell structure "frist_level_contrasts"
        % this cell structure will be used as "scans" for the SPM analysis
        jobs{1}.spm.stats.factorial_design.des.t1.scans = cellstr(char(frist_level_contrasts));
        
        % here we could add covariates to the model, on the second level
        % that is usually further information about the subjects
        jobs{1}.spm.stats.factorial_design.cov = struct('c', {}, 'cname', {}, 'iCFI', {}, 'iCC', {}); % Covariates
        jobs{1}.spm.stats.factorial_design.multi_cov = struct('files', {}, 'iCFI', {}, 'iCC', {}); % Multiple covaraites
        
        jobs{1}.spm.stats.factorial_design.masking.tm.tm_none = 1;% Threshold masking
        jobs{1}.spm.stats.factorial_design.masking.im = 1; % Implicit Mask (Yes)
        jobs{1}.spm.stats.factorial_design.masking.em = {''}; % Explicit Mask
        jobs{1}.spm.stats.factorial_design.globalc.g_omit = 1;% Global calculation
        jobs{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1; % Global normalisation
        jobs{1}.spm.stats.factorial_design.globalm.glonorm = 1; % Normalisation
        %% Estimate (2nd-level)
        
        % To estimate the models we again, as in the first level, use the
        % Classical/frequentistic procedure
        % Thus, we only need the just specified SPM.mat-File,
        % that we will find the previously defined "conDir"
        conDir = fullfile(model_2nd, 'Contrast_ShotvsScene');
        
        jobs{2}.spm.stats.fmri_est.spmmat = {fullfile(conDir,'SPM.mat')};
        jobs{2}.spm.stats.fmri_est.write_residuals = 0;
        jobs{2}.spm.stats.fmri_est.method.Classical = 1;
        
        
        
        %% Contrasts (via Contrast Manager)
        % After estimatind the model, we can now use the SPM.mat-File to calculate
        % the contrasts on the second level
        % Agian, define the conDir for the focused contrast
        conDir = fullfile(model_2nd, 'Contrast_ShotvsScene');
        
        % get the SPM.mat
        jobs{3}.spm.stats.con.spmmat = {fullfile(conDir,'SPM.mat')};
        
        % Conrast %
        % The contrasts for a one sample t-test are pretty simple.
        % As the first level con-Images already include the contrast
        % the beta-Images from the second level already give us the
        % consitent clusters across all subjects
        % So, we only need to weigh the beta-Image with one to let SPM
        % calculate the appropriate t-map that we can then intepret
        % significant clusters for our contrast that are consistent under
        % consideration of the individual differences in the sample
        
        % Thus we just need to define the Name of our Contrast
        % Usually the contrasts are named: Con1 > Con2
        jobs{3}.spm.stats.con.consess{1}.tcon.name = 'Scene > Shot';%
        jobs{3}.spm.stats.con.consess{1}.tcon.convec = 1;% contrast weight
        
        jobs{3}.spm.stats.con.consess{2}.tcon.name = 'Shot > Scene';%
        jobs{3}.spm.stats.con.consess{2}.tcon.convec = -1;% contrast weight
        
        spm_jobman('run',jobs); %RUN
        clear jobs
        
        % Now that the second level analysis is done, you can look at results using
        % the "Results" button in SPM!
        
    end

%% Second level model Parametric modulators

    function[] = second_level_Param(PM)
        
        disp(['Contrasts for ',PM, 'Model'])
        
        model_2nd = fullfile(study_dir, 'runWise_Second_Level', ['Model_',PM]);
        if ~exist(model_2nd,'dir')
            mkdir(model_2nd);
        end
        
        %% Specify 2nd-level
        
        
        % For each second level comparision we will create a seperate folder
        % that is named after the contrast
        conDir = fullfile(model_2nd, [PM,'_Effect']); % define folder name %!!!!!!!
        if ~exist(conDir, 'dir')
            mkdir(conDir);
        end
        
        clear jobs;
        
        % This "conDir" will be the directory for the analysis in SPM
        jobs{1}.spm.stats.factorial_design.dir = {conDir};
        
        % Additionally, we need the correct con-Images of the first level contrasts
        % for which we want to calculate the second level model
        
        % Therefore, we need to go into the model folder of each subject
        % and select the con-Image with the appropriate number for the contrast
        % we fouc the second level analysis on (e.g., con_0001)
        
        frist_level_contrasts = cell(number_subjects,1);
        for k=1:number_subjects
            frist_level_contrasts{k} = fullfile(study_dir,subjects(k,:),['Model_runWise_', PM],'con_0005.nii,1'); % enter con_image number %!!!!!!!
        end
        % The paths to each con-Image are saved in the cell structure "frist_level_contrasts"
        % this cell structure will be used as "scans" for the SPM analysis
        jobs{1}.spm.stats.factorial_design.des.t1.scans = cellstr(char(frist_level_contrasts));
        
        % here we could add covariates to the model, on the second level
        % that is usually further information about the subjects
        jobs{1}.spm.stats.factorial_design.cov = struct('c', {}, 'cname', {}, 'iCFI', {}, 'iCC', {}); % Covariates
        jobs{1}.spm.stats.factorial_design.multi_cov = struct('files', {}, 'iCFI', {}, 'iCC', {}); % Multiple covaraites
        
        jobs{1}.spm.stats.factorial_design.masking.tm.tm_none = 1;% Threshold masking
        jobs{1}.spm.stats.factorial_design.masking.im = 1; % Implicit Mask (Yes)
        jobs{1}.spm.stats.factorial_design.masking.em = {''}; % Explicit Mask
        jobs{1}.spm.stats.factorial_design.globalc.g_omit = 1;% Global calculation
        jobs{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1; % Global normalisation
        jobs{1}.spm.stats.factorial_design.globalm.glonorm = 1; % Normalisation
        %% Estimate (2nd-level)
        
        % To estimate the models we again, as in the first level, use the
        % Classical/frequentistic procedure
        % Thus, we only need the just specified SPM.mat-File,
        % that we will find the previously defined "conDir"
        conDir = fullfile(model_2nd, [PM,'_Effect']);
        
        jobs{2}.spm.stats.fmri_est.spmmat = {fullfile(conDir,'SPM.mat')};
        jobs{2}.spm.stats.fmri_est.write_residuals = 0;
        jobs{2}.spm.stats.fmri_est.method.Classical = 1;
        
        
        
        %% Contrasts (via Contrast Manager)
        % After estimatind the model, we can now use the SPM.mat-File to calculate
        % the contrasts on the second level
        % Agian, define the conDir for the focused contrast
        conDir = fullfile(model_2nd, [PM,'_Effect']);
        
        % get the SPM.mat
        jobs{3}.spm.stats.con.spmmat = {fullfile(conDir,'SPM.mat')};
        
        % Conrast %
        % The contrasts for a one sample t-test are pretty simple.
        % As the first level con-Images already include the contrast
        % the beta-Images from the second level already give us the
        % consitent clusters across all subjects
        % So, we only need to weigh the beta-Image with one to let SPM
        % calculate the appropriate t-map that we can then intepret
        % significant clusters for our contrast that are consistent under
        % consideration of the individual differences in the sample
        
        % Thus we just need to define the Name of our Contrast
        % Usually the contrasts are named: Con1 > Con2
        jobs{3}.spm.stats.con.consess{1}.tcon.name = [PM,'_Effect'];%
        jobs{3}.spm.stats.con.consess{1}.tcon.convec = 1;% contrast weight
        
        spm_jobman('run',jobs); %RUN
        clear jobs
        
        % Now that the second level analysis is done, you can look at results using
        % the "Results" button in SPM!
        
    end
end