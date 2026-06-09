#!/bin/bash

if [ $# -ne 3 ] ; then 
  echo "Incorrect Number of Paramaters Specified"
  echo "Usage: <bedpostx folder> <T1 image in standard space> <xfms folder>"
else
  BedpostXFolder=$1
  T1Image=$2
  xfmsFolder=$3

  #BedpostXFolder="/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot/data.bedpostX"
  #T1Image="/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot/ForFreeSurfer/Glasser_Pilot.nii.gz"
  #xfmsFolder="/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot/ForFreeSurfer/xfms"

  if [ ! -e "$BedpostXFolder"/tmp ] ; then
    mkdir "$BedpostXFolder"/tmp
  else
    rm -r "$BedpostXFolder"/tmp
    mkdir "$BedpostXFolder"/tmp
  fi

  if [ ! -e "$BedpostXFolder"Cut ] ; then
    mkdir "$BedpostXFolder"Cut
  else
    rm -r "$BedpostXFolder"Cut
    mkdir "$BedpostXFolder"Cut
  fi
  
  mkdir "$BedpostXFolder"/tmp/x
  mkdir "$BedpostXFolder"/tmp/y
  mkdir "$BedpostXFolder"/tmp/z
  fslsplit "$BedpostXFolder"/nodif_brain_mask.nii.gz "$BedpostXFolder"/tmp/x/ -x
  fslsplit "$BedpostXFolder"/nodif_brain_mask.nii.gz "$BedpostXFolder"/tmp/y/ -y
  fslsplit "$BedpostXFolder"/nodif_brain_mask.nii.gz "$BedpostXFolder"/tmp/z/ -z
  xdim=`fslval "$BedpostXFolder"/nodif_brain_mask.nii.gz dim1`
  ydim=`fslval "$BedpostXFolder"/nodif_brain_mask.nii.gz dim2`
  zdim=`fslval "$BedpostXFolder"/nodif_brain_mask.nii.gz dim3`
  x=0
  while [ $x -lt $xdim ] ; do
    if [ $x -lt 10 ] ; then
      Zeroes="000"
    elif [[ $x -gt 9 && $x -lt 100 ]] ; then
      Zeroes="00"
    elif [[ $x -gt 99 && $x -lt 1000 ]] ; then
      Zeroes="0"
    fi
    SliceContent=`fslstats "$BedpostXFolder"/tmp/x/"$Zeroes""$x".nii.gz -M | cut -d  "." -f 1`
    if [[ $SliceContent -eq 0 && -z $sizex ]] ; then
      minx=$x
    elif [ $SliceContent -gt 0 ] ; then
      sizex=$x
    fi
    x=`echo "$x + 1" | bc`
  done
  if [ -z $minx ] ; then
    minx=0
  else
    minx=`echo "$minx + 1" | bc`
  fi
  
  sizex=`echo "$sizex - $minx + 1" | bc`

  y=0
  while [ $y -lt $ydim ] ; do
    if [ $y -lt 10 ] ; then
      Zeroes="000"
    elif [[ $y -gt 9 && $y -lt 100 ]] ; then
      Zeroes="00"
    elif [[ $y -gt 99 && $y -lt 1000 ]] ; then
      Zeroes="0"
    fi
    SliceContent=`fslstats "$BedpostXFolder"/tmp/y/"$Zeroes""$y".nii.gz -M | cut -d  "." -f 1`
    if [[ $SliceContent -eq 0 && -z $sizey ]] ; then
      miny=$y
    elif [ $SliceContent -gt 0 ] ; then
      sizey=$y
    fi
    y=`echo "$y + 1" | bc`
  done
  if [ -z $miny ] ; then
    miny=0
  else
    miny=`echo "$miny + 1" | bc`
  fi
  sizey=`echo "$sizey - $miny + 1" | bc`

  z=0
  while [ $z -lt $zdim ] ; do
    if [ $z -lt 10 ] ; then
      Zeroes="000"
    elif [[ $z -gt 9 && $z -lt 100 ]] ; then
      Zeroes="00"
    elif [[ $z -gt 99 && $z -lt 1000 ]] ; then
      Zeroes="0"
    fi
    SliceContent=`fslstats "$BedpostXFolder"/tmp/z/"$Zeroes""$z".nii.gz -M | cut -d  "." -f 1`
    if [[ $SliceContent -eq 0 && -z $sizez ]] ; then
      minz=$z
    elif [ $SliceContent -gt 0 ] ; then
      sizez=$z
    fi
    z=`echo "$z + 1" | bc`
  done
  if [ -z $minz ] ; then
    minz=0
  else
    minz=`echo "$minz + 1" | bc`
  fi
  sizez=`echo "$sizez - $minz + 1" | bc`

  echo "MinX:" $minx
  echo "SizeX:" $sizex
  echo "MinY:" $miny
  echo "SizeY:" $sizey
  echo "MinZ:" $minz
  echo "SizeZ:" $sizez

  if [ ! -e "$BedpostXFolder"/mean_fsamples.nii.gz ] ; then
    mean_f=`ls "$BedpostXFolder" | grep mean_f.samples | wc -l`
    i=2
    fslmathsSTRING=""
    while [ $i -le $mean_f ] ; do
      fslmathsSTRING=`echo "$fslmathsSTRING""-add ""$BedpostXFolder""/mean_f""$i""samples "`
      i=`echo "$i + 1" | bc`
    done
    fslmaths "$BedpostXFolder"/mean_f1samples $fslmathsSTRING "$BedpostXFolder"/mean_fsamples
  fi
  
  DIR=`pwd`
  cd "$BedpostXFolder"
    FileList=`ls *.nii.gz`
  cd $DIR
  for File in $FileList ; do
    tdim=`fslval "$BedpostXFolder"/$File dim4`
    fslroi "$BedpostXFolder"/$File "$BedpostXFolder"Cut/$File $minx $sizex $miny $sizey $minz $sizez 0 $tdim
  done
  
  bet $T1Image "$T1Image"_brain
  flirt -in "$BedpostXFolder"Cut/mean_fsamples -ref "$T1Image"_brain -out "$BedpostXFolder"Cut/mean_fsamples2standard -omat $xfmsFolder/diffcut2standard.mat
  convert_xfm -omat $xfmsFolder/standard2diffcut.mat -inverse $xfmsFolder/diffcut2standard.mat
  
  rm -r "$BedpostXFolder"/tmp
fi
    
