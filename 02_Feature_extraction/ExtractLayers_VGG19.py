# -*- coding: utf-8 -*-
"""
Created on Tue Aug  4 15:02:47 2026

@author: f_meck01
"""

"""
frame_paths: ordered list of extracted frames at 3 FPS for one clip
layer: 'relu3_1' for low/mid-level, 'fc6' for high-level
"""


def load_vgg19(layer='fc6'):

    import torch
    import torchvision.models as models

    model = models.vgg19(pretrained=True)
    model.eval()

    if layer == 'relu3_1':
        # Extract ReLU after 3rd conv block, 1st conv layer
        extractor = torch.nn.Sequential(*list(model.features.children())[:12])
    elif layer == 'fc6':
        # Extract after first FC layer with ReLU
        extractor = torch.nn.Sequential(
            model.features,
            model.avgpool,
            torch.nn.Flatten(),
            model.classifier[0],  # fc6
            model.classifier[1]   # ReLU6
        )
    return model, extractor

def extract_features(frame_paths, extractor):
    import torchvision.transforms as transforms
    import torch
    from PIL import Image

    
    transform = transforms.Compose([
        transforms.Resize((224, 224)),
        transforms.ToTensor(),
        transforms.Normalize([0.485,0.456,0.406],[0.229,0.224,0.225])
    ])
    
    features = []
    for path in frame_paths:
        img = Image.open(path).convert('RGB')
        tensor = transform(img).unsqueeze(0)
        with torch.no_grad():
            feat = extractor(tensor)
            features.append(feat.flatten().unsqueeze(0))
            
    return features
    

def consecutive_cosine_distance(features):
    from torch.nn.functional import cosine_similarity
    import numpy as np

    distances = [np.nan]

    for i in range(1, len(features)):
        d = 1 - cosine_similarity(
            features[i-1],
            features[i]
        ).item()

        distances.append(d)

    return np.array(distances)

def sort_key(path):
      name = os.path.basename(path)

      trial = int(re.search(r"trial(\d+)", name).group(1))
      frame = int(re.search(r"_(\d{4})\.png$", name).group(1))

      return (trial, frame)


### run model
import os
import glob
import torch
import re
import pandas as pd
import numpy as np

imgRootDir = r'...\FrameStimuli_cropped'
outDirRoot = r'...\Analyze_feature'

outDir = os.path.join(outDirRoot, 'VGG19')
if not os.path.exists(outDir):
    os.makedirs(outDir)

conditions = ['Scene_4s', 'Scene_12s', 'Scene_36s', 'Shot_4s', 'Shot_12s', 'Shot_36s']

layers = [
    'relu3_1'
    ,'fc6'
    ]


for lay in layers:
   
    model1, extr1 = load_vgg19(lay)
    clip_means_all = []
    
    for con in conditions:
        imgDir = os.path.join(imgRootDir, con)
        
        imgPaths = glob.glob(imgDir + '/*.png')
        filenames = [os.path.basename(p) for p in imgPaths]

        imgPaths = sorted(imgPaths, key=sort_key)
        filenames = [os.path.basename(p) for p in imgPaths]
        trial_numbers = [ int(re.search(r"trial(\d+)", f).group(1)) for f in filenames]
        
        feat_con = extract_features(imgPaths, extr1)
        outFeatFile = outDir + '/' + con + '_features_' + lay + '.pt'
        torch.save(feat_con, outFeatFile)
        
        dist_con = consecutive_cosine_distance(feat_con)

        results = pd.DataFrame({
                "filename": filenames,
                "trial": trial_numbers,
                "distance": dist_con})
        
        results.loc[results["trial"] != results["trial"].shift(), "distance"] = np.nan
        
        results_out = outDir + '/' + con + '_results_' + lay + '.csv'
        
        results.to_csv(results_out)
        
        
        clip_means = np.array(results.groupby("trial")["distance"].mean())
        clip_means_all = np.append(clip_means_all, clip_means) 
        
    mean_out = outDir + '/all_means_' + lay + '.csv'
    np.savetxt(mean_out, clip_means_all, delimiter=",")
        
        
    


