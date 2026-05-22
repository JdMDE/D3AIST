#!/bin/bash
function CreateSubdirs {
 printf -v mainsubdir '%s%s%s' "P" "$1" "/"
 region=$2
 printf -v Rsubdir '%s%s%s%s%s' "$mainsubdir" "C" "$1" "_Area" "$region"
 printf -v Imasubdir '%s%s%s%s' "$mainsubdir" "C" "$1" "_Ima" "$region" 
 mkdir -p $mainsubdir
 mkdir -p $Rsubdir
 mkdir -p $Imasubdir
}

CreateSubdirs 1 c
CreateSubdirs 1 e
CreateSubdirs 2 d
CreateSubdirs 2 f
CreateSubdirs 5 h
CreateSubdirs 6 a

mkdir -p ./data
mkdir -p ./data/local
mkdir -p ./results/local
mkdir -p ./figures/local

mkdir -p ./data/RES_PANC
mkdir -p ./results
mkdir -p ./results/RES_PANC
mkdir -p ./figures
mkdir -p ./figures/RES_PANC
