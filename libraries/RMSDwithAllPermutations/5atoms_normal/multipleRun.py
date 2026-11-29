#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jul 22 10:47:53 2021

@author: smaofinejad
"""
import sys, os

if(len(sys.argv) < 1):
    print("The input must be like --> file1.pdb file2.pdb ... fileN.pdb or *.pdb");
    sys.exit(1);


for currentName in sys.argv[1:]:
    print(currentName)
    os.system("./test " + currentName);