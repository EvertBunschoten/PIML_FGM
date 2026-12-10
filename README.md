# Modeling Premixed Flames with Physics-Informed Machine Learning

Repository containing the scripts and instructions needed to reproduce the data in the paper titled "Modeling premixed flames with physics-informed machine learning"

## Setup

Linux operating system.

Clone the (SU2 DataMiner)[https://github.com/su2code/SU2_DataMiner.git] github repository. 
Set up the python envirionment according to the SU2 DataMiner setup instructions.

Download and set up SU2.

## Step 1: Generate Configurations

Run the script 0:generate_configs.py. This will create SU2 DataMiner configurations used to train the MLPs with data-fitting and physics-informed machine learning.

```
>>> python 0\:generate_config.py
```

## Step 2: Generate Flamelet Data

