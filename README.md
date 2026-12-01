# Beyond Scenes and Shots

This repository provides code used in data preparation and analysis in the paper *Beyond Scenes and Shots - Examining which Parametric Stimulus Properties Modulate the Cortical Processing during Movie* Viewing (Mecklenbrauck, Muñoz, \& Schubotz, in preparation).

Requirements:

* MATLAB, R(Studio)
* Python
* SPM12, FSL
* [MarsBaR Toolbox](https://marsbar-toolbox.github.io/download.html) for SPM12

### Stimulus Creation and Experiment

More information on the creation of the stimulus material based on the the movie *Forrest Gump* (Zemeckis, 1994) can be found in the [Github repository](https://github.com/FalkMeck/Time_Points_or_Plot_Points) of the companion paper [Mecklenbrauck \& Schubotz (2026)](https://doi.org/10.1016/j.neuroimage.2026.121809).

## Contents

### 01\_Preprocessing

**preprocessing\_Movie\_HINTS.m**

1. PREPARTION:

   * make\_folders(): creates folder structure
   * dicom2nifti\_epis() and dicom2nifti\_anat(): converts DICOM to NIfTI files
   * rename\_niftis(): relabels nifty files, because SPM filenames are too long, can cause issues
   * Manual reorientation: checking data and rigidly reorienting  anatomical and functional files to MNI template
2. FIELD MAP CORRECTION

   * ap\_pa\_4d(): creates 4D epi with 6 images (last 3 epis from scan and last 3/5 reverse phase encoding direction images)
   * epis\_4d(): makes all blocks separate 4D epi files to be handled by FSL
   * Switching to FSL:
   * epis\_3d(): makes topupped epis to 3D files again to be handled by SPM
3. PREPROCESSING

   * slicetiming(): We used the first slice as reference, since due to multislice acquisition no other slice stood out, so we left it at default.
   * realignment(): For multiple blocks/runs SPM first aligns each run’s first volume to the first volume of the first run, then all images are aligned to the first image of their respective block, then a mean image is created and all images are aligned to that mean image. The mean image necessary for coregistration.
   * coregistration(): Aligning anatomy to mean image of functional data.
   * segmentation(): Segmenting the coregistered anatomy into grey matter, white matter, CSF, bone and skin. Grey matter, white matter and CSF are normalized as well to MNI space using estimated deformation field as they will be used for data extaction necessary for then uisance regression.
   * normalisation\_epis(): Normalizing all the function files to MNI space and resampling them to 2.5 x 2.5 x 2.5 mm³ voxels.
   * normalisation\_anat(): Normalizing bias field corrected anatomy (not that necessary)
   * smoothing(): Smoothing with recommended the 6 x 6 x 6 mm³ Gaussian smoothing kernel.



**topup\_MH.sh**

We then switch to FSL for topup field map correction. The code was run on a Linux machine. It estimates the field map correction from AP-PA-phase encoding direction file und then applies correction to all blocks separately.

### 02\_Feature\_extraction

**Luminance\_an\_MotionEnergy.m**

* [Luminance](https://de.mathworks.com/matlabcentral/answers/858825-how-to-get-luminance-of-an-image): average greyscale value
* Motion Energy [(Ramseyer, 2020)](https://doi.org/10.1037/cou0000407):  Pixelwise differnces between adjacent frames

**ExtractLayers\_VGG19.py**

Calulating the cosine difference between the VGG-19 Image Classification [(Simonyan \& Zisserman, 2015)](http://arxiv.org/abs/1409.1556) representaions of adjacent frames. Based on [Setti et al. (2025)](https://www.nature.com/articles/s41597-025-06077-3) we considered the following layers:

* RelU3\_1 = Low-level visual variability (mirroring V1 representaions)
* ReLU after FC6 = High-level visual variabiltiy (providing object information)

Necessary packages and version are listed in **vgg\_env.txt**.

**FaceDetection.m** (requires MATLAB >= 2025a)
Applies the [faceDetector](https://de.mathworks.com/help/vision/ref/facedetector.html). Detects faces using pretrained RetinaFace face detector.
Add-On Required: This feature requires the Computer Vision Toolbox Model for RetinaFace Face Detection add-on.

**trial\_info\_all.csv**

This file contains all included stimulus features of interest. Some (e.g., arousal mean) were already determined in the scope of the [previous analysis](https://github.com/FalkMeck/Time_Points_or_Plot_Points).

### 03\_Analysis

#### 01\_Whole\_Brain\_Modelling

**runWise\_Modelling\_Movie\_HINTS.m**

Run the whole-brian modelling for the unmodulated as well as the modulated models including the stimulus features of interest: *Luminance*, *Motion Energy*, *Low-level VGG-19*, *High-level VGG-19*, *Character Changes*, *Arousal Mean*, *Face Ratio*, *Word Count*

* get\_onset\_corrected(): extract onsets and durations from the experimental files, calcualting the run-wise *z*-scaled parametric modulator vecotrs
* model\_specification(): specifiy run-wise block-design model
* model\_estimation(): estiamte run wise block-design model
* calculatecontrasts(): calcaulte subject-wise Shot > 0, Scene > 0, Shot > Scene and Scene > Shot constrast as well as PM > 0 for moudlated models
* second\_level\_ScSh(): calculate Secondlevel Scene > Shot contrasts for both modulated and unmodualted models
* if modulated, second\_level\_Param(): calcaulte the second level PM effect for each modulator

**runWise\_ROI\_Maps\_and\_Extraction.m**

This Scribt creates the ROI masks, calculates the *F*-values from model comparision and then voxel-wise extracts the parametric effects, mopdel improvment *F*-values and Scene > Shot contrast reduction for all modulated models for every subject in each ROI.

* make\_cluster\_ROIs(): in prepration we extracted all unmodulated clusters as MarsBaR ROI-files using the MarsBaR GUI, this code then makes the files to NIFTI-masks
* split\_clusters\_watershed(): Larger masks that cover multiple areas are split using a watershed algorthim applied on the inverse *t*-maps
* extract\_RSS\_maps(): voxel-wise residual sums of sqaures are calculated
* extract\_R2\_F\_maps(): based on RSS we calcualted teh voxel-wise R²- and *F*-maps that compares each modulated with the unmodluated model
* extract\_voxels\_ModelComp(): voxel-wise extraction of the RSS, R² and *F* from all ROIs
* extract\_voxels\_SceneShot(): voxel-wise extraction of the Scene > Shot differnces between teh modulated and unmodualted models, positive values indicate a reduction in Scene > Shot effect after the  addition of a parametric modulator
* extract\_voxels\_PMeffect(): voxel-wise extraction of effect of each parametric modulator in the ROIs
* make\_analysis\_files(): saving one summary file for all varaibles across all subjects per ROI



#### 02\_Modulation\_Analysis

**runWise\_Modulation\_final.R**

This Scripts loads all extracted varaibles per ROI and calculates separate multi-level models for each variable (β, *F*, Δ) and each ROI. We used bootstrapping (*N* = 5000) to evaluate the significance. The script also includes the code for plotting the results.

**MakeFigure\_3\_Integrated\_ABCPanels.R**

Creates the integrated view of across all ROI for the results of each variable (*Figure 3*; β, *F*, Δ) to visulize the result patterns based on the output: *Boot\_summary\_PMbeta\_all\_EMM.xlsx*, *Boot\_summary\_FValues\_all\_EMM.xlsx*, *Boot\_summary\_Diff\_all\_EMM.xlsx* (from *runWise\_Modulation\_final.R*) and *MFA\_scores\_and\_clusters.xlsx* from (*./03\_Multi\_factor\_Analysis/MFA\_Code.r*). ROI are sorted by the clustering results of the hierarchical clustering following the Multi-factor Analysis (*./03\_Multi\_factor\_Analysis/MFA\_Code.r*).



#### 03\_Multi\_factor\_Analysis

**MFA\_Code.r**

Conducts both the MFA as well as the hierarchical clustering based on the Dimensions result from the MFA. Requires the outputfiles: Boot\_summary\_PMbeta\_all\_EMM.xlsx\*, *Boot\_summary\_FValues\_all\_EMM.xlsx*, *Boot\_summary\_Diff\_all\_EMM.xlsx* (from *runWise\_Modulation\_final.R*). MFA uses the *FactoMineR* package by [Lê et al. (2008)](https://www.jstatsoft.org/article/view/v025i01). Also produces als the supplementary figures and tables from Appendix B.

**MakeFigure\_4\_Integrated\_MFA.R**
Creates *Figure 4* based on the results of *MFA\_Code.r*. Specifically requires the output file *MovieHINTS\_MFA\_results.rds*


#### Data

**_ROI_Analysis**

Directory contains csv-Files of the extracted β, *F*, and Δ values for all 14 ROIs. Data form the basis for ROI analysis (i.e., runWise\_Modulation\_final.R).

**_MFA_and_Clustering**
Directory contains the Estimated Marginal Means results for β, *F*, and Δ from runWise\_Modulation\_final.R that form the basis for the Multi-factor Analysis and following hierarchical clustering (i.e., MFA\_Code.r).