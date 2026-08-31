# -*- coding: utf-8 -*-
#I am truly sorry for anyone else that has to use this file 
import os
import sys
import traceback
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation
from mpl_toolkits.axes_grid1 import make_axes_locatable
plt.rcParams['savefig.facecolor']='white'
import utilities.imaging.analysis as alsis
import imaging.zernikemod as zern
import metrology
import matplotlib.colors as colors

def slash(file_path: str) -> str:
    """
    Double the backslashes in a Windows file path string.
    
    Args:
        file_path (str): Input file path string, either raw (r'path') or regular string
        
    Returns:
        str: String with backslashes doubled, properly escaped
    """
    # First, convert to raw string representation to handle escape sequences
    raw_path = file_path.encode('unicode_escape').decode('utf-8')
    # Then replace single backslashes with double backslashes
    return raw_path

def Plot_Simple (da, dax, title,cbar_title, colormap='Spectral_r',fs = 12, ax_fs=20):
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    
    fig, (axa) = plt.subplots(1,1,figsize = (8,8))
    fig.suptitle(title,fontsize = fs *2)
    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap)

    cbara = plt.colorbar(ima)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.tick_params(labelsize=ax_fs)
    
def FlatPlotSingle (da, dax, title,cbar_title, colormap='Spectral_r',fs = 12, ax_fs=20,unit ="um",vFrac=1,sym=True):
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    
    fig, (axa) = plt.subplots(1,1,figsize = (8,8))
    #fig.suptitle(title,fontsize = fs *2)
    #outside = max( -(np.nanmin(da) - np.nanmin(da)*vFrac),np.nanmax(da)-np.nanmax(da)*vFrac)
    outside = max(alsis.vminvmax_q(da,vFrac)[0],alsis.vminvmax_q(da,vFrac)[1]) 
    
    if sym:
        ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap,vmin = -outside ,vmax = outside)
    else:
        ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap,vmin = alsis.vminvmax_q(da,vFrac)[0] ,vmax = alsis.vminvmax_q(da,vFrac)[1])
    
    '''
    bellow this is all because you can only take the robust PV of a square array because of
    how Zernike Polynomials work. So it makes a square array with all NaNs in the new space.
    '''
    da_xleng = da.shape[0]
    da_yleng = da.shape[1]
    
    if da_xleng > da_yleng:
        difxa = 0
        difya = da_xleng - da_yleng
      
    if da_xleng < da_yleng:
        difya = 0
        difxa = da_yleng - da_xleng
        
    if da_xleng == da_yleng:
        difxa = 0
        difya = 0
    
    da_square = np.pad(da,((0,difxa),(0,difya)),'constant',constant_values = 100000)
    da_square = np.where(da_square==100000, np.nan, da_square)

    


    rmsa = alsis.rms(da)
    pva = alsis.ptov_q(da,95)
    pvra = zern.ptov_r(da_square,N=35)
    
    cbara = plt.colorbar(ima)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.set_title(title,fontsize = fs*1.25)
    axa.text(.99, 1.03,"\nRMS {:0.2f} ".format(rmsa)+unit+"\n" , fontsize=fs, ha='right', va='top', transform=axa.transAxes)
    axa.text(.99, .99,"\nPV95 {:0.2f} ".format(pva)+unit+"\n" , fontsize=fs, ha='right', va='top',transform=axa.transAxes)
    axa.tick_params(labelsize=ax_fs)
    
def FlatPlotGrad (da, dax, title,cbar_title, colormap='bwr',fs = 12, ax_fs=20,unit ="um",vFrac=0.7):
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    
    fig, (axa) = plt.subplots(1,1,figsize = (8,8))
    #fig.suptitle(title,fontsize = fs *2)
    
    '''
    This sets the colors for the outer vFrac points to be all the same because gradient figures will always have extreme outliers
    It does it symetericly so that the central color of the bar falls at zero works well with bwr
    
    The commented out alsis.vminvmax_q(da,vFrac)[0] theroeticly does that but I like the outside 
    '''
    #outside = max( -(np.nanmin(da) - np.nanmin(da)*vFrac),np.nanmax(da)-np.nanmax(da)*vFrac)
    outside = max(alsis.vminvmax_q(da,vFrac)[0],alsis.vminvmax_q(da,vFrac)[1]) 
    
    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap,vmin = -outside ,vmax = outside)

   

   
    
    
    '''
    bellow this is all because you can only take the robust PV of a square array because of
    how Zernike Polynomials work. So it makes a square array with all NaNs in the new space.
    '''
    da_xleng = da.shape[0]
    da_yleng = da.shape[1]
    
    if da_xleng > da_yleng:
        difxa = 0
        difya = da_xleng - da_yleng
      
    if da_xleng < da_yleng:
        difya = 0
        difxa = da_yleng - da_xleng
        
    if da_xleng == da_yleng:
        difxa = 0
        difya = 0
    
    da_square = np.pad(da,((0,difxa),(0,difya)),'constant',constant_values = 100000)
    da_square = np.where(da_square==100000, np.nan, da_square)

    


    rmsa = alsis.rms(da)
    pva = alsis.ptov_q(da,95)
    pvra = zern.ptov_r(da_square,N=35)
    
    cbara = plt.colorbar(ima)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.set_title(title,fontsize = fs*1.25)
    axa.text(.99, 1.03,"\nRMS {:0.2f} ".format(rmsa)+unit+"\n" , fontsize=fs, ha='right', va='top', transform=axa.transAxes)
    #axa.text(.99, .99,"\nPV95 {:0.2f} ".format(pva)+unit+"\n" , fontsize=fs, ha='right', va='top',transform=axa.transAxes)
    axa.tick_params(labelsize=ax_fs)
    
def FlatPlotSingleA (da, dax, title,cbar_title, colormap='Spectral_r',fs = 12, ax_fs=20,vFrac=1,give_RMS=False ):
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    
    fig, (axa) = plt.subplots(1,1,figsize = (8,8))
    #fig.suptitle(title,fontsize = fs *2)

    
    '''
    bellow this is all because you can only take the robust PV of a square array because of
    how Zernike Polynomials work. So it makes a square array with all NaNs in the new space.
    '''
    da_xleng = da.shape[0]
    da_yleng = da.shape[1]
    
    if da_xleng > da_yleng:
        difxa = 0
        difya = da_xleng - da_yleng
      
    if da_xleng < da_yleng:
        difya = 0
        difxa = da_yleng - da_xleng
        
    if da_xleng == da_yleng:
        difxa = 0
        difya = 0
    
    da_square = np.pad(da,((0,difxa),(0,difya)),'constant',constant_values = 100000)
    da_square = np.where(da_square==100000, np.nan, da_square)

    
    outsidea = max(alsis.vminvmax_q(da,vFrac)[0],alsis.vminvmax_q(da,vFrac)[1]) 
    
    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap,vmin = -outsidea ,vmax = outsidea)

    rmsa = alsis.rms(da)
    pva = alsis.ptov(da)
    pvra = zern.ptov_r(da_square,N=35)
    
    cbara = plt.colorbar(ima)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.set_title(title,fontsize = fs*1.25)
    axa.text(.99, 1.03,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
    axa.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pva), fontsize=fs, ha='right', va='top',transform=axa.transAxes)
    #axa.text(15, 17,"\nPV {:0.1f} nm\n".format(pva*1e3), fontsize=fs)
    axa.tick_params(labelsize=ax_fs)
    
    if give_RMS:
        return(rmsa)
        
def FlatPlotSingle_FET (da, dax, title,cbar_title, colormap='Spectral_r',fs = 12, ax_fs=20):
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    
    fig, (axa) = plt.subplots(1,1,figsize = (12,8))
    fig.suptitle(title,fontsize = fs *2)
    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap)
    
    '''
    bellow this is all because you can only take the robust PV of a square array because of
    how Zernike Polynomials work. So it makes a square array with all NaNs in the new space.
    '''
    da_xleng = da.shape[0]
    da_yleng = da.shape[1]
    
    if da_xleng > da_yleng:
        difxa = 0
        difya = da_xleng - da_yleng
      
    if da_xleng < da_yleng:
        difya = 0
        difxa = da_yleng - da_xleng
        
    if da_xleng == da_yleng:
        difxa = 0
        difya = 0
    
    da_square = np.pad(da,((0,difxa),(0,difya)),'constant',constant_values = 100000)
    da_square = np.where(da_square==100000, np.nan, da_square)

    


    rmsa = alsis.rms(da)
    pva = alsis.ptov(da)
    pvra = zern.ptov_r(da_square,N=35)
    
    cbara = plt.colorbar(ima)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    #axa.set_title(title,fontsize = fs*1.25)
    axa.text(42, 51,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs)
    axa.text(42, 48.5,"\nPVr {:0.2f} um\n".format(pvra), fontsize=fs)
    #axa.text(15, 17,"\nPV {:0.1f} um\n".format(pva), fontsize=fs)
    axa.tick_params(labelsize=ax_fs)
    
def FlatPlotSingleSegment ( da, dax, title,cbar_title, colormap='Spectral_r',fs = 12, ax_fs=20):
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    
    fig, (axa) = plt.subplots(figsize = (8,8),layout="constrained")
  

    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap)

  
    dal = [item for sublist in da for item in sublist]
  

    dal.sort()
    size = len(dal)

    da_cut = dal [int(size*0.025):int(size*0.975)]

    rmsa = alsis.rms(da)
    pv95 = alsis.ptov(da_cut)


    
    cbara = plt.colorbar(ima,fraction=0.044, pad=0.04)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.set_title('Mirror Figure',fontsize = fs*1.25)
    axa.text(35, 4.8,"\nRMS {:0.1f} nm\n".format(rmsa), fontsize=fs)
    axa.text(35, 4.5,"\nPV95 {:0.1f} nm\n".format(pv95), fontsize=fs)
    axa.set_aspect(10)
    axa.tick_params(labelsize=ax_fs)
    


def FlatPlotSingleAXRO (cell_volt, da, dax, title,cbar_title, colormap='Spectral_r',fs = 12, ax_fs=20):
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    
    cell_space = np.linspace(1,20,20)
    
    fig, (axb,axa) = plt.subplots(1,2,figsize = (15,8),layout="constrained")
    
    fig.suptitle(title,fontsize = fs *2)

    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap, vmin = -0.15, vmax = 0.2)

    imb = axb.plot(cell_space,cell_volt)
  

  
    dal = [item for sublist in da for item in sublist]
  

    dal.sort()
    size = len(dal)

    da_cut = dal [int(size*0.025):int(size*0.975)]

    rmsa = alsis.rms(da)
    pv95 = alsis.ptov(da_cut)


    
    cbara = plt.colorbar(ima,fraction=0.044, pad=0.04)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.set_title('Influence Function',fontsize = fs*1.25)
    axa.text(34, 5.65,"RMS {:0.1f} nm\nPV95 {:0.1f} nm".format(rmsa*1e3,pv95*1e3), fontsize=fs,bbox=dict(boxstyle="square,pad=0.2", fc="white", ec="black", lw=1, alpha=1))
    #axa.text(34, 5.3,"\nPV95 {:0.1f} nm\".format(pv95*1e3), fontsize=fs)
    axa.set_aspect(10)
    axa.tick_params(labelsize=ax_fs)
    
    axb.set_xlabel('Cell Number',fontsize = fs)
    axb.set_ylabel('Voltage',fontsize = fs)
    axb.set_ylim(-0.3,10)
    axb.set_title('Cell Voltage',fontsize = fs*1.25)
    axb.set_aspect(1.97) 
    axb.tick_params(labelsize=ax_fs)
    
def FlatPlotInterferogram (da, dax,title, colormap='gray',fs = 12, ax_fs=8):
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    
    fig, (axa) = plt.subplots(1,1,figsize = (6,6))
    
    ima = axa.imshow(da,aspect = 'equal',cmap = colormap,extent = extent_a)
    
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.set_title(title,fontsize = fs*1.5)
    axa.tick_params(labelsize=ax_fs,width= 20, colors='white',labelcolor='black')
    
def FlatPlotInterferogramFB (da,db, title, colormap='gray',fs = 12, ax_fs=20):
    
    
    fig, (axa,axb) = plt.subplots(1,2,figsize = (20,10))
    fig.suptitle(title,fontsize = fs *2.5)
    
    ima = axa.imshow(da,aspect = 'equal',cmap = colormap)
    imb = axb.imshow(db,aspect = 'equal',cmap = colormap)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.set_title('Centered',fontsize = fs*2)
    axa.tick_params(labelsize=ax_fs)

    axb.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axb.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axb.set_title('Offset',fontsize = fs*2)
    axb.tick_params(labelsize=ax_fs)
    
def FlatPlotTripleA (da, dax,db,dbx,ds,dsx, title,cbar_title, title1,title2,title3 = 'Difference Between the Measurements', colormap='Spectral_r',fs = 25, ax_fs=20):
    
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    extent_b = [-np.shape(db)[1]*dbx/2,np.shape(db)[1]*dbx/2,-np.shape(db)[0]*dbx/2,np.shape(db)[0]*dbx/2]

    
    fig, (axa,axb,axs) = plt.subplots(1,3,figsize = (50,15))
    
    fig.suptitle(title,fontsize = fs *2)
    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap)
    imb = axb.imshow(db,extent = extent_b,aspect = 'equal',cmap = colormap)
    ims = axs.imshow(ds,extent = extent_b,aspect = 'equal',cmap = colormap)
    
    rmsa = alsis.rms(da)
    pva = alsis.ptov(da)
    rmsb = alsis.rms(db)
    pvb = alsis.ptov(db)
    rmss = alsis.rms(ds)
    pvs = alsis.ptov(ds)
    
    cbara = plt.colorbar(ima)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    cbarb = plt.colorbar(imb)
    cbarb.set_label(cbar_title, fontsize=fs)
    cbarb.ax.tick_params(labelsize=fs*0.75)
    cbars = plt.colorbar(ims)
    cbars.set_label(cbar_title, fontsize=fs)
    cbars.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.set_title( title1,fontsize = fs*1.25)
    # statsa = ("\nRMS {:0.2f} nm\n".format(rmsa*1e3),
    #           "\nPV {:0.2f} nm\n".format(pva*1e3))
    # bboxa = dict(boxstyle='round', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axa.text(24, 40,statsa,fontsize = fs,bbox=bboxa,
    #         transform=axa.transAxes, horizontalalignment='right')
    axa.text(24.5, 41.5,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs)
    axa.text(24.5, 37.5,"\nPV {:0.2f} um\n".format(pva), fontsize=fs)
    axa.tick_params(labelsize=ax_fs)
    
    axb.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axb.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axb.set_title( title2,fontsize = fs*1.25)
    axb.text(24.5, 41.,"\nRMS {:0.2f} um\n".format(rmsb), fontsize=fs)
    axb.text(24.5, 37.5,"\nPV {:0.2f} um\n".format(pvb), fontsize=fs)
    axb.tick_params(labelsize=ax_fs)
    
    axs.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axs.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axs.set_title( title3,fontsize = fs*1.25)
    axs.text(24.5, 41.,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs)
    axs.text(24.5, 37.5,"\nPV {:0.2f} um\n".format(pvs), fontsize=fs)
    axs.tick_params(labelsize=ax_fs)
    
def FlatPlotTriple (da, dax,db,dbx,ds,dsx, title,cbar_title, title1,title2,title3 = 'Difference Between the Measurements', colormap='Spectral_r',fs = 25, ax_fs=20):
    
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    extent_b = [-np.shape(db)[1]*dbx/2,np.shape(db)[1]*dbx/2,-np.shape(db)[0]*dbx/2,np.shape(db)[0]*dbx/2]

    
    fig, (axa,axb,axs) = plt.subplots(1,3,figsize = (50,15))
    
    fig.suptitle(title,fontsize = fs *2)
    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap)
    imb = axb.imshow(db,extent = extent_b,aspect = 'equal',cmap = colormap)
    ims = axs.imshow(ds,extent = extent_b,aspect = 'equal',cmap = colormap)
    
    rmsa = alsis.rms(da)
    pva = alsis.ptov(da)
    rmsb = alsis.rms(db)
    pvb = alsis.ptov(db)
    rmss = alsis.rms(ds)
    pvs = alsis.ptov(ds)
    
    cbara = plt.colorbar(ima)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    cbarb = plt.colorbar(imb)
    cbarb.set_label(cbar_title, fontsize=fs)
    cbarb.ax.tick_params(labelsize=fs*0.75)
    cbars = plt.colorbar(ims)
    cbars.set_label(cbar_title, fontsize=fs)
    cbars.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.set_title( title1,fontsize = fs*1.25)
    # statsa = ("\nRMS {:0.2f} nm\n".format(rmsa*1e3),
    #           "\nPV {:0.2f} nm\n".format(pva*1e3))
    # bboxa = dict(boxstyle='round', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axa.text(24, 40,statsa,fontsize = fs,bbox=bboxa,
    #         transform=axa.transAxes, horizontalalignment='right')
    axa.text(19, 33,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs)
    axa.text(19, 30,"\nPV {:0.2f} um\n".format(pva), fontsize=fs)
    axa.tick_params(labelsize=ax_fs)
    
    axb.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axb.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axb.set_title( title2,fontsize = fs*1.25)
    axb.text(19,33,"\nRMS {:0.2f} um\n".format(rmsb), fontsize=fs)
    axb.text(19,30,"\nPV {:0.2f} um\n".format(pvb), fontsize=fs)
    axb.tick_params(labelsize=ax_fs)
    
    axs.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axs.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axs.set_title( title3,fontsize = fs*1.25)
    axs.text(19,33,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs)
    axs.text(19,30,"\nPV {:0.2f} um\n".format(pvs), fontsize=fs)
    axs.tick_params(labelsize=ax_fs)
    
def FlatPlotTripleB (da, dax,db,dbx,ds,dsx, title,cbar_title, title1,title2,title3 = 'Difference Between the Measurements', colormap='Spectral_r',fs = 25, ax_fs=20,st_fs=30,
                     shared_color_scale=False,shared_color_scale_first_two=False,PV_zern = False,zern_num=35,save=False,save_title='set the title you idiot',vFrac=1,three_axial=True):
    
    
    """
    Create three plots with optional shared color scaling.
    
    Parameters:
    -----------
    da, db, ds : array-like
        Input data arrays for the three plots
    dax, dbx, dsx : float
        Scale factors for the x-axis extents
    title : str
        Main title for the figure
    cbar_title : str
        Title for the colorbar
    title1, title2, title3 : str
        Titles for the individual subplots
    colormap : str, optional
        Colormap to use (default: 'Spectral_r')
    fs : int, optional
        Font size (default: 25)
    ax_fs : int, optional
        Axis label font size (default: 20)
    shared_color_scale : bool, optional
        If True, all plots will use the same color scale. If False, each plot will have its own scale. (default: True)
    PV_zern: bool
        If True the PV will appear as a PVr instead of PV95
    zern_num: int
        Number of terms in the Zernike aperoximation
    vFrac: float
        between 0 and 1 the fraction of the distance from the median to the exteme that the colormap is applied over 
    """
    # Calculate extents
    extent_a = [-np.shape(da)[1]*dax/2, np.shape(da)[1]*dax/2, -np.shape(da)[0]*dax/2, np.shape(da)[0]*dax/2]
    extent_b = [-np.shape(db)[1]*dbx/2, np.shape(db)[1]*dbx/2, -np.shape(db)[0]*dbx/2, np.shape(db)[0]*dbx/2]
    
    # Create figure and subplots
    fig, (axa, axb, axs) = plt.subplots(1, 3, figsize=(50, 20),layout='constrained')
    fig.suptitle(title, fontsize=fs*2)
    
    if shared_color_scale:
        
            if shared_color_scale_first_two:
                'not working yet'
                # Find global min and max for consistent color scaling
                vmin = min(np.nanmin(da), np.nanmin(db))
                vmax = max(np.nanmax(da), np.nanmax(db))
                
                # Create plots with shared color scaling
                ima = axa.imshow(da, extent=extent_a, cmap=colormap, vmin=vmin, vmax=vmax)
                imb = axb.imshow(db, extent=extent_b,  cmap=colormap, vmin=vmin, vmax=vmax)
                ims = axs.imshow(ds, extent=extent_b,  cmap=colormap)
                
                # Create a single colorbar for first two plots
                cbar = fig.colorbar(ims, ax=[axa, axb], shrink=0.8, aspect=30)
                cbar.set_label(cbar_title, fontsize=fs)
                cbar.ax.tick_params(labelsize=fs*0.75)
                
                cbars = plt.colorbar(ims, ax=axs)
                cbars.set_label(cbar_title, fontsize=fs)
                cbars.ax.tick_params(labelsize=fs*0.75)
                
            else: 
                # Find global min and max for consistent color scaling
                vmin = min(np.nanmin(da), np.nanmin(db), np.nanmin(ds),-np.nanmax(da), -np.nanmax(db), -np.nanmax(ds))
                vmax = max(np.nanmax(da), np.nanmax(db), np.nanmax(ds),-np.nanmin(da), -np.nanmin(db), -np.nanmin(ds))
                
                # Create plots with shared color scaling
                ima = axa.imshow(da, extent=extent_a, cmap=colormap, vmin=vmin, vmax=vmax)
                imb = axb.imshow(db, extent=extent_b,  cmap=colormap, vmin=vmin, vmax=vmax)
                ims = axs.imshow(ds, extent=extent_b,  cmap=colormap, vmin=vmin, vmax=vmax)
                
                # Create a single colorbar for all plots
                cbar = fig.colorbar(ims, ax=[axa, axb, axs], shrink=0.8, aspect=30)
                cbar.set_label(cbar_title, fontsize=ax_fs)
                cbar.ax.tick_params(labelsize=fs)

    
   
        
    else:
        # Create plots with individual but symetric color scaling
        
        outsidea = max(alsis.vminvmax_q(da,vFrac)[0],alsis.vminvmax_q(da,vFrac)[1]) 
        
        ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap,vmin = -outsidea ,vmax = outsidea)

        outsideb = max(alsis.vminvmax_q(db,vFrac)[0],alsis.vminvmax_q(db,vFrac)[1]) 
        
        imb = axb.imshow(db,extent = extent_b,aspect = 'equal',cmap = colormap,vmin = -outsideb ,vmax = outsideb)
        
        outsides = max(alsis.vminvmax_q(ds,vFrac)[0],alsis.vminvmax_q(ds,vFrac)[1]) 
        
        ims = axs.imshow(ds,extent = extent_b,aspect = 'equal',cmap = colormap,vmin = -outsides ,vmax = outsides)
        
        # Create individual colorbars
        cbara = plt.colorbar(ima, ax=axa,shrink=0.8, aspect=30)
        cbara.set_label(cbar_title, fontsize=fs)
        cbara.ax.tick_params(labelsize=fs*0.75)
        
        cbarb = plt.colorbar(imb, ax=axb,shrink=0.8, aspect=30)
        cbarb.set_label(cbar_title, fontsize=fs)
        cbarb.ax.tick_params(labelsize=fs*0.75)
        
        cbars = plt.colorbar(ims, ax=axs,shrink=0.8, aspect=30)
        cbars.set_label(cbar_title, fontsize=fs)
        cbars.ax.tick_params(labelsize=fs*0.75)
    
   
    
    # Calculate statistics
    if PV_zern:
            
        da_xleng = da.shape[0]
        da_yleng = da.shape[1]
        
        if da_xleng > da_yleng:
            difxa = 0
            difya = da_xleng - da_yleng
          
        if da_xleng < da_yleng:
            difya = 0
            difxa = da_yleng - da_xleng
            
        if da_xleng == da_yleng:
            difxa = 0
            difya = 0
        
        da_square = np.pad(da,((0,difxa),(0,difya)),'constant',constant_values = 100000)
        da_square = np.where(da_square==100000, np.nan, da_square)
    
        
        rmsa = alsis.rms(da)
        pva = zern.ptov_r(da_square,N=zern_num)
        
        db_xleng = db.shape[0]
        db_yleng = db.shape[1]
        
        if db_xleng > db_yleng:
            difxb = 0
            difyb = db_xleng - db_yleng
            difxa = 0
            difya = da_xleng - da_yleng
          
        if db_xleng < db_yleng:
            difyb = 0
            difxb = db_yleng - db_xleng
            
        if db_xleng == db_yleng:
            difxb = 0
            difyb = 0
        
        db_square = np.pad(db,((0,difxb),(0,difyb)),'constant',constant_values = 100000)
        db_square = np.where(db_square==100000, np.nan, db_square)
    
        
        rmsb = alsis.rms(db)
        pvb = zern.ptov_r(db_square,N=zern_num)
        
        ds_xleng = ds.shape[0]
        ds_yleng = ds.shape[1]
        
        if ds_xleng > ds_yleng:
            difxs = 0
            difys = ds_xleng - ds_yleng
          
        if ds_xleng < ds_yleng:
            difys = 0
            difxs = ds_yleng - ds_xleng
            
        if ds_xleng == ds_yleng:
            difxs = 0
            difys = 0
        
        ds_square = np.pad(ds,((0,difxs),(0,difys)),'constant',constant_values = 100000)
        ds_square = np.where(ds_square==100000, np.nan, ds_square)
    
        
        rmss = alsis.rms(ds)
        pvs = zern.ptov_r(ds_square,N=zern_num)
    
    else:
        rmsa = alsis.rms(da)
        pva = alsis.ptov_q(da,95)
        rmsb = alsis.rms(db)
        pvb = alsis.ptov_q(db,95)
        rmss = alsis.rms(ds)
        pvs = alsis.ptov_q(ds,95)
    
    # Configure axes and labels
    axa.set_xlabel('Azimuthal Dimension (mm)', fontsize=ax_fs)
    axa.set_ylabel('Axial Dimension (mm)', fontsize=ax_fs)
    axa.set_title(title1, fontsize=st_fs)
    axa.text(.99, 1.02,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
    if PV_zern:
        axa.text(.99, .98,"\nPVz {:0.2f} um\n".format(pva), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
    else:
        axa.text(.99, .98,"\nPV95 {:0.2f} um\n".format(pva), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
    axa.tick_params(labelsize=ax_fs)
    
    axb.set_xlabel('Azimuthal Dimension (mm)', fontsize=ax_fs)
    
    axb.set_title(title2, fontsize=st_fs)
    axb.text(.99, 1.02,"\nRMS {:0.2f} um\n".format(rmsb), fontsize=fs, ha='right', va='top', transform=axb.transAxes)
    if PV_zern:
        axb.text(.99, .98,"\nPVz {:0.2f} um\n".format(pvb), fontsize=fs, ha='right', va='top', transform=axb.transAxes)
    else:
        axb.text(.99, .98,"\nPV95 {:0.2f} um\n".format(pvb), fontsize=fs, ha='right', va='top', transform=axb.transAxes)
    axb.tick_params(labelsize=ax_fs)
    
    axs.set_xlabel('Azimuthal Dimension (mm)', fontsize=ax_fs)
    
    axs.set_title(title3, fontsize=st_fs)
    axs.text(.99, 1.02,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
    if PV_zern:
        axs.text(.99, .98,"\nPVz {:0.2f} um\n".format(pvs), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
    else:
        axs.text(.99, .98,"\nPV95 {:0.2f} um\n".format(pvs), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
    axs.tick_params(labelsize=ax_fs)
    
    if three_axial:
        axs.set_ylabel('Axial Dimension (mm)', fontsize=ax_fs)
        axb.set_ylabel('Axial Dimension (mm)', fontsize=ax_fs)
    
    if save:
        'dosent work'
        print('saving')
        plt.savefig(save_title)

def FlatPlotTripleTAO(da, dax, db, dbx, ds, dsx, title, cbar_title, title1, title2, title3='Difference Between the Measurements', 
                    colormap='Spectral_r', fs=25, ax_fs=20, shared_color_scale=True, PV_zern = False,zern_num=35):
    """
    Create three plots with optional shared color scaling.
    
    Parameters:
    -----------
    da, db, ds : array-like
        Input data arrays for the three plots
    dax, dbx, dsx : float
        Scale factors for the x-axis extents
    title : str
        Main title for the figure
    cbar_title : str
        Title for the colorbar
    title1, title2, title3 : str
        Titles for the individual subplots
    colormap : str, optional
        Colormap to use (default: 'Spectral_r')
    fs : int, optional
        Font size (default: 25)
    ax_fs : int, optional
        Axis label font size (default: 20)
    shared_color_scale : bool, optional
        If True, all plots will use the same color scale. If False, each plot will have its own scale. (default: True)
    """
    # Calculate extents
    extent_a = [-np.shape(da)[1]*dax/2, np.shape(da)[1]*dax/2, -np.shape(da)[0]*dax/2, np.shape(da)[0]*dax/2]
    extent_b = [-np.shape(db)[1]*dbx/2, np.shape(db)[1]*dbx/2, -np.shape(db)[0]*dbx/2, np.shape(db)[0]*dbx/2]
    
    # Create figure and subplots
    fig, (axa, axb, axs) = plt.subplots(1, 3, figsize=(50, 15))
    fig.suptitle(title, fontsize=fs*2)
    
    if shared_color_scale:
        # Find global min and max for consistent color scaling
        vmin = min(np.nanmin(da), np.nanmin(db), np.nanmin(ds))
        vmax = max(np.nanmax(da), np.nanmax(db), np.nanmax(ds))
        
        # Create plots with shared color scaling
        ima = axa.imshow(da, extent=extent_a, aspect=10, cmap=colormap, vmin=vmin, vmax=vmax)
        imb = axb.imshow(db, extent=extent_b, aspect=10, cmap=colormap, vmin=vmin, vmax=vmax)
        ims = axs.imshow(ds, extent=extent_b, aspect=10, cmap=colormap, vmin=vmin, vmax=vmax)
        
        # Create a single colorbar for all plots
        cbar = fig.colorbar(ims, ax=[axa, axb, axs], shrink=0.8, aspect=30)
        cbar.set_label(cbar_title, fontsize=fs)
        cbar.ax.tick_params(labelsize=fs*0.75)
    else:
        # Create plots with individual color scaling
        ima = axa.imshow(da, extent=extent_a, aspect=10, cmap=colormap)
        imb = axb.imshow(db, extent=extent_b, aspect=10, cmap=colormap)
        ims = axs.imshow(ds, extent=extent_b, aspect=10, cmap=colormap)
        
        # Create individual colorbars
        cbara = plt.colorbar(ima, ax=axa)
        cbara.set_label(cbar_title, fontsize=fs)
        cbara.ax.tick_params(labelsize=fs*0.75)
        
        cbarb = plt.colorbar(imb, ax=axb)
        cbarb.set_label(cbar_title, fontsize=fs)
        cbarb.ax.tick_params(labelsize=fs*0.75)
        
        cbars = plt.colorbar(ims, ax=axs)
        cbars.set_label(cbar_title, fontsize=fs)
        cbars.ax.tick_params(labelsize=fs*0.75)
    
    # Calculate statistics
    if PV_zern:
            
        da_xleng = da.shape[0]
        da_yleng = da.shape[1]
        
        if da_xleng > da_yleng:
            difxa = 0
            difya = da_xleng - da_yleng
          
        if da_xleng < da_yleng:
            difya = 0
            difxa = da_yleng - da_xleng
            
        if da_xleng == da_yleng:
            difxa = 0
            difya = 0
        
        da_square = np.pad(da,((0,difxa),(0,difya)),'constant',constant_values = 100000)
        da_square = np.where(da_square==100000, np.nan, da_square)
    
        
        rmsa = alsis.rms(da)
        pva = zern.ptov_r(da_square,N=zern_num)
        
        db_xleng = db.shape[0]
        db_yleng = db.shape[1]
        
        if db_xleng > db_yleng:
            difxb = 0
            difyb = db_xleng - db_yleng
            difxa = 0
            difya = da_xleng - da_yleng
          
        if db_xleng < db_yleng:
            difyb = 0
            difxb = db_yleng - db_xleng
            
        if db_xleng == db_yleng:
            difxb = 0
            difyb = 0
        
        db_square = np.pad(db,((0,difxb),(0,difyb)),'constant',constant_values = 100000)
        db_square = np.where(db_square==100000, np.nan, db_square)
    
        
        rmsb = alsis.rms(db)
        pvb = zern.ptov_r(db_square,N=zern_num)
        
        ds_xleng = ds.shape[0]
        ds_yleng = ds.shape[1]
        
        if ds_xleng > ds_yleng:
            difxs = 0
            difys = ds_xleng - ds_yleng
          
        if ds_xleng < ds_yleng:
            difys = 0
            difxs = ds_yleng - ds_xleng
            
        if ds_xleng == ds_yleng:
            difxs = 0
            difys = 0
        
        ds_square = np.pad(ds,((0,difxs),(0,difys)),'constant',constant_values = 100000)
        ds_square = np.where(ds_square==100000, np.nan, ds_square)
    
        
        rmss = alsis.rms(ds)
        pvs = zern.ptov_r(ds_square,N=zern_num)
    
    else:
        rmsa = alsis.rms(da)
        pva = alsis.ptov_q(da,95)
        rmsb = alsis.rms(db)
        pvb = alsis.ptov_q(db,95)
        rmss = alsis.rms(ds)
        pvs = alsis.ptov_q(ds,95)
    
    # Configure axes and labels
    axa.set_xlabel('Azimuthal Dimension (mm)', fontsize=fs)
    axa.set_ylabel('Axial Dimension (mm)', fontsize=fs)
    axa.set_title(title1, fontsize=fs*1.25)
    axa.text(.99, 1.03,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
    if PV_zern:
        axa.text(.99, .99,"\nPVr {:0.2f} um\n".format(pva), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
    else:
        axa.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pva), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
    axa.tick_params(labelsize=ax_fs)
    
    axb.set_xlabel('Azimuthal Dimension (mm)', fontsize=fs)
    axb.set_ylabel('Axial Dimension (mm)', fontsize=fs)
    axb.set_title(title2, fontsize=fs*1.25)
    axb.text(.99, 1.03,"\nRMS {:0.2f} um\n".format(rmsb), fontsize=fs, ha='right', va='top', transform=axb.transAxes)
    if PV_zern:
        axb.text(.99, .99,"\nPVr {:0.2f} um\n".format(pvb), fontsize=fs, ha='right', va='top', transform=axb.transAxes)
    else:
        axb.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pvb), fontsize=fs, ha='right', va='top', transform=axb.transAxes)
    axb.tick_params(labelsize=ax_fs)
    
    axs.set_xlabel('Azimuthal Dimension (mm)', fontsize=fs)
    axs.set_ylabel('Axial Dimension (mm)', fontsize=fs)
    axs.set_title(title3, fontsize=fs*1.25)
    axs.text(.99, 1.03,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
    if PV_zern:
        axs.text(.99, .99,"\nPVr {:0.2f} um\n".format(pvs), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
    else:
        axs.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pvs), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
    axs.tick_params(labelsize=ax_fs)
    
def FlatPlotTripleOpti(da, dax, db, dbx, ds, dsx, merits, title, cbar_title, title1, title2, title3='Difference Between the Measurements', 
                    colormap='Spectral_r', fs=25, ax_fs=20, shared_color_scale=True, PV_zern = False,zern_num=35, man_min_max = False,vmin=1,vmax=1,vFrac=1,logscale=False,slopeunits=False):
    """
    Create three plots with optional shared color scaling.
    
    Parameters:
    -----------
    da, db, ds : array-like
        Input data arrays for the three plots
    dax, dbx, dsx : float
        Scale factors for the x-axis extents
    title : str
        Main title for the figure
    cbar_title : str
        Title for the colorbar
    title1, title2, title3 : str
        Titles for the individual subplots
    colormap : str, optional
        Colormap to use (default: 'Spectral_r')
    fs : int, optional
        Font size (default: 25)
    ax_fs : int, optional
        Axis label font size (default: 20)
    shared_color_scale : bool, optional
        If True, all plots will use the same color scale. If False, each plot will have its own scale. (default: True)
    """
    # Calculate extents
    extent_a = [-np.shape(da)[1]*dax/2, np.shape(da)[1]*dax/2, -np.shape(da)[0]*dax/2, np.shape(da)[0]*dax/2]
    extent_b = [-np.shape(db)[1]*dbx/2, np.shape(db)[1]*dbx/2, -np.shape(db)[0]*dbx/2, np.shape(db)[0]*dbx/2]
    
    # Create figure and subplots
    fig, (axa, axb, axs) = plt.subplots(1, 3, figsize=(50, 15))
    fig.suptitle(title, fontsize=fs*2)
    
    if shared_color_scale:
        
        if man_min_max:
            vmin= vmin
            vmax = vmax
        else:
            # Find global min and max for consistent color scaling
            #print((alsis.vminvmax_q(da,vFrac)[0],alsis.vminvmax_q(da,vFrac)[1],alsis.vminvmax_q(db,vFrac)[0],alsis.vminvmax_q(db,vFrac)[1],alsis.vminvmax_q(ds,vFrac)[0],alsis.vminvmax_q(ds,vFrac)[1]))
            outside = max(alsis.vminvmax_q(da,vFrac)[0],-alsis.vminvmax_q(da,vFrac)[1],alsis.vminvmax_q(db,vFrac)[0],-alsis.vminvmax_q(db,vFrac)[1],alsis.vminvmax_q(ds,vFrac)[0],-alsis.vminvmax_q(ds,vFrac)[1])
            #print(outside)
            vmin = -outside
            vmax= outside
        if logscale:    
            norm = colors.SymLogNorm(linthresh=1.0, vmin=vmin, vmax=vmax, base=10)
            # Create plots with shared color scaling
            ima = axa.imshow(da, extent=extent_a, aspect=1, cmap=colormap, norm=norm)
            imb = axb.imshow(db, extent=extent_b, aspect=1, cmap=colormap,norm=norm)
            ims = axs.imshow(ds, extent=extent_b, aspect=1, cmap=colormap, norm=norm)
        else:
            ima = axa.imshow(da, extent=extent_a, aspect=1, cmap=colormap, vmin=vmin, vmax=vmax)
            imb = axb.imshow(db, extent=extent_b, aspect=1, cmap=colormap, vmin=vmin, vmax=vmax)
            ims = axs.imshow(ds, extent=extent_b, aspect=1, cmap=colormap, vmin=vmin, vmax=vmax)
        
        # Create a single colorbar for all plots
        cbar = fig.colorbar(ims, ax=[axa, axb, axs], shrink=0.8, aspect=30)
        cbar.set_label(cbar_title, fontsize=fs)
        cbar.ax.tick_params(labelsize=fs*0.75)
    else:
        # Create plots with individual color scaling
        ima = axa.imshow(da, extent=extent_a, aspect=10, cmap=colormap)
        imb = axb.imshow(db, extent=extent_b, aspect=10, cmap=colormap)
        ims = axs.imshow(ds, extent=extent_b, aspect=10, cmap=colormap)
        
        # Create individual colorbars
        cbara = plt.colorbar(ima, ax=axa)
        cbara.set_label(cbar_title, fontsize=fs)
        cbara.ax.tick_params(labelsize=fs*0.75)
        
        cbarb = plt.colorbar(imb, ax=axb)
        cbarb.set_label(cbar_title, fontsize=fs)
        cbarb.ax.tick_params(labelsize=fs*0.75)
        
        cbars = plt.colorbar(ims, ax=axs)
        cbars.set_label(cbar_title, fontsize=fs)
        cbars.ax.tick_params(labelsize=fs*0.75)
    
    # Calculate statistics
    if PV_zern:
            
        da_xleng = da.shape[0]
        da_yleng = da.shape[1]
        
        if da_xleng > da_yleng:
            difxa = 0
            difya = da_xleng - da_yleng
          
        if da_xleng < da_yleng:
            difya = 0
            difxa = da_yleng - da_xleng
            
        if da_xleng == da_yleng:
            difxa = 0
            difya = 0
        
        da_square = np.pad(da,((0,difxa),(0,difya)),'constant',constant_values = 100000)
        da_square = np.where(da_square==100000, np.nan, da_square)
    
        
        rmsa = alsis.rms(da)
        pva = zern.ptov_r(da_square,N=zern_num)
        
        db_xleng = db.shape[0]
        db_yleng = db.shape[1]
        
        if db_xleng > db_yleng:
            difxb = 0
            difyb = db_xleng - db_yleng
            difxa = 0
            difya = da_xleng - da_yleng
          
        if db_xleng < db_yleng:
            difyb = 0
            difxb = db_yleng - db_xleng
            
        if db_xleng == db_yleng:
            difxb = 0
            difyb = 0
        
        db_square = np.pad(db,((0,difxb),(0,difyb)),'constant',constant_values = 100000)
        db_square = np.where(db_square==100000, np.nan, db_square)
    
        
        rmsb = alsis.rms(db)
        pvb = zern.ptov_r(db_square,N=zern_num)
        
        ds_xleng = ds.shape[0]
        ds_yleng = ds.shape[1]
        
        if ds_xleng > ds_yleng:
            difxs = 0
            difys = ds_xleng - ds_yleng
          
        if ds_xleng < ds_yleng:
            difys = 0
            difxs = ds_yleng - ds_xleng
            
        if ds_xleng == ds_yleng:
            difxs = 0
            difys = 0
        
        ds_square = np.pad(ds,((0,difxs),(0,difys)),'constant',constant_values = 100000)
        ds_square = np.where(ds_square==100000, np.nan, ds_square)
    
        
        rmss = alsis.rms(ds)
        pvs = zern.ptov_r(ds_square,N=zern_num)
    
    else:
        rmsa = alsis.rms(da)
        pva = alsis.ptov_q(da,95)
        rmsb = alsis.rms(db)
        pvb = alsis.ptov_q(db,95)
        rmss = alsis.rms(ds)
        pvs = alsis.ptov_q(ds,95)
    
    # Configure axes and labels
    if slopeunits:
        axa.set_xlabel('Azimuthal Dimension (mm)', fontsize=fs)
        axa.set_ylabel('Axial Dimension (mm)', fontsize=fs)
        axa.set_title(title1, fontsize=fs*1.25)
        axa.text(.99, 1.03,"\nRMS {:0.2f} arcsec\n".format(rmsa), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
        if PV_zern:
            axa.text(.99, .99,"\nPVr {:0.2f} arcsec\n".format(pva), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
        else:
            axa.text(.99, .99,"\nPV95 {:0.2f} arcsec\n".format(pva), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
        axa.tick_params(labelsize=ax_fs)
        
        axa.text(.99, .95,"\nE68 {:0.2f} arcsec\n".format(merits[0][0]), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
        axa.text(.99, .91,"\nHPD {:0.2f} arcsec\n".format(merits[0][1]), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
        
        axb.set_xlabel('Azimuthal Dimension (mm)', fontsize=fs)
        axb.set_ylabel('Axial Dimension (mm)', fontsize=fs)
        axb.set_title(title2, fontsize=fs*1.25)
        axb.text(.99, 1.03,"\nRMS {:0.2f} arcsec\n".format(rmsb), fontsize=fs, ha='right', va='top', transform=axb.transAxes)
        if PV_zern:
            axb.text(.99, .99,"\nPVr {:0.2f} arcsec\n".format(pvb), fontsize=fs, ha='right', va='top', transform=axb.transAxes)
        else:
            axb.text(.99, .99,"\nPV95 {:0.2f} arcsec\n".format(pvb), fontsize=fs, ha='right', va='top', transform=axb.transAxes)
        axb.tick_params(labelsize=ax_fs)
        
        axs.set_xlabel('Azimuthal Dimension (mm)', fontsize=fs)
        axs.set_ylabel('Axial Dimension (mm)', fontsize=fs)
        axs.set_title(title3, fontsize=fs*1.25)
        axs.text(.99, 1.03,"\nRMS {:0.2f} arcsec\n".format(rmss), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
        if PV_zern:
            axs.text(.99, .99,"\nPVr {:0.2f} arcsec\n".format(pvs), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
        else:
            axs.text(.99, .99,"\nPV95 {:0.2f} arcsec\n".format(pvs), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
        axs.tick_params(labelsize=ax_fs)    
        
        axs.text(.99, .95,"\nE68 {:0.2f} arcsec\n".format(merits[-1][0]), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
        axs.text(.99, .91,"\nHPD {:0.2f} arcsec\n".format(merits[-1][1]), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
    else:
        axa.set_xlabel('Azimuthal Dimension (mm)', fontsize=fs)
        axa.set_ylabel('Axial Dimension (mm)', fontsize=fs)
        axa.set_title(title1, fontsize=fs*1.25)
        axa.text(.99, 1.03,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
        if PV_zern:
            axa.text(.99, .99,"\nPVr {:0.2f} um\n".format(pva), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
        else:
            axa.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pva), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
        axa.tick_params(labelsize=ax_fs)
        
        axa.text(.99, .95,"\nE68 {:0.2f} arcsec\n".format(merits[0][0]), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
        axa.text(.99, .91,"\nHPD {:0.2f} arcsec\n".format(merits[0][1]), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
        
        axb.set_xlabel('Azimuthal Dimension (mm)', fontsize=fs)
        axb.set_ylabel('Axial Dimension (mm)', fontsize=fs)
        axb.set_title(title2, fontsize=fs*1.25)
        axb.text(.99, 1.03,"\nRMS {:0.2f} um\n".format(rmsb), fontsize=fs, ha='right', va='top', transform=axb.transAxes)
        if PV_zern:
            axb.text(.99, .99,"\nPVr {:0.2f} um\n".format(pvb), fontsize=fs, ha='right', va='top', transform=axb.transAxes)
        else:
            axb.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pvb), fontsize=fs, ha='right', va='top', transform=axb.transAxes)
        axb.tick_params(labelsize=ax_fs)
        
        axs.set_xlabel('Azimuthal Dimension (mm)', fontsize=fs)
        axs.set_ylabel('Axial Dimension (mm)', fontsize=fs)
        axs.set_title(title3, fontsize=fs*1.25)
        axs.text(.99, 1.03,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
        if PV_zern:
            axs.text(.99, .99,"\nPVr {:0.2f} um\n".format(pvs), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
        else:
            axs.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pvs), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
        axs.tick_params(labelsize=ax_fs)    
        
        axs.text(.99, .95,"\nE68 {:0.2f} arcsec\n".format(merits[-1][0]), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
        axs.text(.99, .91,"\nHPD {:0.2f} arcsec\n".format(merits[-1][1]), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
    
def FlatPlotTriplePredict (da, dax,db,dbx,ds,dsx, title,cbar_title, title1,title2,title3 = 'Difference Between the Measurements', colormap='Spectral_r',fs = 25, ax_fs=20,cutoffpv = 50,):
    
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    extent_b = [-np.shape(db)[1]*dbx/2,np.shape(db)[1]*dbx/2,-np.shape(db)[0]*dbx/2,np.shape(db)[0]*dbx/2]

    
    fig, (axa,axb,axs) = plt.subplots(1,3,figsize = (50,15))
  
    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap)
    imb = axb.imshow(db,extent = extent_b,aspect = 'equal',cmap = colormap)
    ims = axs.imshow(ds,extent = extent_b,aspect = 'equal',cmap = colormap)
    
    rmsa = alsis.rms(da)
    pva = alsis.ptov_q(da,95)
    rmsb = alsis.rms(db)
    pvb = alsis.ptov_q(db,95)
    rmss = alsis.rms(ds)
    pvs = alsis.ptov_q(ds,95)
    
    if pvs > cutoffpv:
        fig.suptitle(title+" FAILS CUTOFF",fontsize = fs *2)
    else:
        fig.suptitle(title,fontsize = fs *2)
        
    
    cbara = plt.colorbar(ima)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    cbarb = plt.colorbar(imb)
    cbarb.set_label(cbar_title, fontsize=fs)
    cbarb.ax.tick_params(labelsize=fs*0.75)
    cbars = plt.colorbar(ims)
    cbars.set_label(cbar_title, fontsize=fs)
    cbars.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    
        
    axa.set_title( title1,fontsize = fs)
    # statsa = ("\nRMS {:0.2f} nm\n".format(rmsa*1e3),
    #           "\nPV {:0.2f} nm\n".format(pva*1e3))
    # bboxa = dict(boxstyle='round', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axa.text(24, 40,statsa,fontsize = fs,bbox=bboxa,
    #         transform=axa.transAxes, horizontalalignment='right')
    axa.text(.99, 1.03,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
    axa.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pva), fontsize=fs, ha='right', va='top',transform=axa.transAxes)
    axa.tick_params(labelsize=ax_fs)
    
    axb.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axb.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axb.set_title( title2,fontsize = fs)
    axb.text(.99, 1.03,"\nRMS {:0.2f} um\n".format(rmsb), fontsize=fs, ha='right', va='top', transform=axb.transAxes)
    axb.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pvb), fontsize=fs, ha='right', va='top', transform=axb.transAxes)
    axb.tick_params(labelsize=ax_fs)
    
    axs.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axs.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axs.set_title( title3,fontsize = fs)
    axs.text(.99, 1.03,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
    axs.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pvs), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
    axs.tick_params(labelsize=ax_fs)
    
    return(pvs)

def FlatPlotDoublePredict (da, dax,ds,dsx, title,cbar_title, title1,title3 = 'Difference Between the Measurements', colormap='Spectral_r',fs = 25, ax_fs=20,cutoffpv = 50,):
    
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]


    
    fig, (axa,axs) = plt.subplots(1,2,figsize = (30,15))
  
    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap)
    ims = axs.imshow(ds,extent = extent_a,aspect = 'equal',cmap = colormap)
    
    rmsa = alsis.rms(da)
    pva = alsis.ptov_q(da,95)
    rmss = alsis.rms(ds)
    pvs = alsis.ptov_q(ds,95)
    
    if pvs > cutoffpv:
        fig.suptitle(title+" FAILS CUTOFF",fontsize = fs *2)
    else:
        fig.suptitle(title,fontsize = fs *2)
        
    
    cbara = plt.colorbar(ima)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    cbars = plt.colorbar(ims)
    cbars.set_label(cbar_title, fontsize=fs)
    cbars.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    
        
    axa.set_title( title1,fontsize = fs)
    # statsa = ("\nRMS {:0.2f} nm\n".format(rmsa*1e3),
    #           "\nPV {:0.2f} nm\n".format(pva*1e3))
    # bboxa = dict(boxstyle='round', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axa.text(24, 40,statsa,fontsize = fs,bbox=bboxa,
    #         transform=axa.transAxes, horizontalalignment='right')
    axa.text(.99, 1.03,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
    axa.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pva), fontsize=fs, ha='right', va='top',transform=axa.transAxes)
    axa.tick_params(labelsize=ax_fs)
    
    
    axs.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axs.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axs.set_title( title3,fontsize = fs)
    axs.text(.99, 1.03,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
    axs.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pvs), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
    axs.tick_params(labelsize=ax_fs)
    
    return(pvs)

def FlatPlotDouble (da, dax,ds,dsx, title,cbar_title, title1,title3 = 'Difference Between the Measurements', colormap='Spectral_r',fs = 25, ax_fs=20,cutoffpv = 50,vFrac=1, shared_color_scale= True):
    
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]


    
    fig, (axa,axs) = plt.subplots(1,2,figsize = (40,25))
    
    fig.suptitle(title,fontsize = fs *2,x=0.43,y=0.78)
    if shared_color_scale:
        # Find global min and max for consistent color scaling
        vmin = min(np.nanmin(da), np.nanmin(ds),-np.nanmax(da), -np.nanmax(ds))
        vmax = max(np.nanmax(da), np.nanmax(ds),-np.nanmin(da), -np.nanmin(ds))
        
        # vmin = min( np.nanmin(ds) -np.nanmax(ds))
        # vmax = max(np.nanmax(ds), -np.nanmin(ds))
        
        # Create plots with shared color scaling
        ima = axa.imshow(da, extent=extent_a, cmap=colormap, vmin=vmin, vmax=vmax)
        ims = axs.imshow(ds, extent=extent_a,  cmap=colormap, vmin=vmin, vmax=vmax)
        
        # Create a single colorbar for all plots
        cbar = fig.colorbar(ims, ax=[axa, axs], shrink=0.6, aspect=30)
        cbar.set_label(cbar_title, fontsize=ax_fs)
        cbar.ax.tick_params(labelsize=fs)
    else:
        
        ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap)
        ims = axs.imshow(ds,extent = extent_a,aspect = 'equal',cmap = colormap)
        
        
        cbara = plt.colorbar(ima)
        cbara.set_label(cbar_title, fontsize=fs)
        cbara.ax.tick_params(labelsize=fs*0.75)
        cbars = plt.colorbar(ims)
        cbars.set_label(cbar_title, fontsize=fs)
        cbars.ax.tick_params(labelsize=fs*0.75) 
    
    rmsa = alsis.rms(da)
    pva = alsis.ptov_q(da,95)
    rmss = alsis.rms(ds)
    pvs = alsis.ptov_q(ds,95)
    
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    
        
    axa.set_title( title1,fontsize = fs)
    # statsa = ("\nRMS {:0.2f} nm\n".format(rmsa*1e3),
    #           "\nPV {:0.2f} nm\n".format(pva*1e3))
    # bboxa = dict(boxstyle='round', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axa.text(24, 40,statsa,fontsize = fs,bbox=bboxa,
    #         transform=axa.transAxes, horizontalalignment='right')
    axa.text(.99, 1.03,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs, ha='right', va='top', transform=axa.transAxes)
    axa.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pva), fontsize=fs, ha='right', va='top',transform=axa.transAxes)
    axa.tick_params(labelsize=ax_fs)
    
    
    axs.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axs.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axs.set_title( title3,fontsize = fs)
    axs.text(.99, 1.03,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
    axs.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pvs), fontsize=fs, ha='right', va='top', transform=axs.transAxes)
    axs.tick_params(labelsize=ax_fs)
    
    return
    
def FlatPlotTriple6in (da, dax,db,dbx,ds,dsx, title,cbar_title, colormap='Spectral_r',fs = 25, ax_fs=20):
    
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    extent_b = [-np.shape(db)[1]*dbx/2,np.shape(db)[1]*dbx/2,-np.shape(db)[0]*dbx/2,np.shape(db)[0]*dbx/2]

    
    fig, (axa,axb,axs) = plt.subplots(1,3,figsize = (50,15))
    
    fig.suptitle(title,fontsize = fs *2)
    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap)
    imb = axb.imshow(db,extent = extent_b,aspect = 'equal',cmap = colormap)
    ims = axs.imshow(ds,extent = extent_b,aspect = 'equal',cmap = colormap)
    
    rmsa = alsis.rms(da)
    pva = alsis.ptov(da)
    rmsb = alsis.rms(db)
    pvb = alsis.ptov(db)
    rmss = alsis.rms(ds)
    pvs = alsis.ptov(ds)
    
    cbara = plt.colorbar(ima)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    cbarb = plt.colorbar(imb)
    cbarb.set_label(cbar_title, fontsize=fs)
    cbarb.ax.tick_params(labelsize=fs*0.75)
    cbars = plt.colorbar(ims)
    cbars.set_label(cbar_title, fontsize=fs)
    cbars.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.set_title('First Mesurement',fontsize = fs*1.25)
    # statsa = '\n'.join(("\nRMS {:0.2f} nm\n".format(rmsa*1e3),
    #           "\nPV {:0.2f} nm\n".format(pva*1e3)))
    # bboxa = dict(boxstyle='round', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axa.text(24, 40,statsa,fontsize = fs,bbox=bboxa,
    #         transform=axa.transAxes, horizontalalignment='right')
    axa.text(36, 62,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs)
    axa.text(36, 57,"\nPV {:0.2f} um\n".format(pva), fontsize=fs)
    axa.tick_params(labelsize=ax_fs)
    
    axb.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axb.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axb.set_title('Second Mesurement',fontsize = fs*1.25)
    axb.text(36, 62,"\nRMS {:0.2f} um\n".format(rmsb), fontsize=fs)
    axb.text(36, 57,"\nPV {:0.2f} um\n".format(pvb), fontsize=fs)
    axb.tick_params(labelsize=ax_fs)
    
    axs.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axs.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axs.set_title('Difference Between the Measurements',fontsize = fs*1.25)
    axs.text(36, 62,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs)
    axs.text(36, 57,"\nPV {:0.2f} um\n".format(pvs), fontsize=fs)
    axs.tick_params(labelsize=ax_fs)
    
def FlatPlotTriple2in (da, dax,db,dbx,ds,dsx, title,cbar_title, colormap='Spectral_r',fs = 25, ax_fs=20):
    
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    extent_b = [-np.shape(db)[1]*dbx/2,np.shape(db)[1]*dbx/2,-np.shape(db)[0]*dbx/2,np.shape(db)[0]*dbx/2]

    
    fig, (axa,axb,axs) = plt.subplots(1,3,figsize = (50,15))
    
    fig.suptitle(title,fontsize = fs *2)
    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap, vmin = -4, vmax = 3)
    imb = axb.imshow(db,extent = extent_b,aspect = 'equal',cmap = colormap, vmin = -4, vmax = 3)
    ims = axs.imshow(ds,extent = extent_b,aspect = 'equal',cmap = colormap, vmin = -4, vmax = 3)
    
    rmsa = alsis.rms(da)
    pva = alsis.ptov(da)
    rmsb = alsis.rms(db)
    pvb = alsis.ptov(db)
    rmss = alsis.rms(ds)
    pvs = alsis.ptov(ds)
    
    cbara = plt.colorbar(ima)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    cbarb = plt.colorbar(imb)
    cbarb.set_label(cbar_title, fontsize=fs)
    cbarb.ax.tick_params(labelsize=fs*0.75)
    cbars = plt.colorbar(ims)
    cbars.set_label(cbar_title, fontsize=fs)
    cbars.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.set_title('First Mesurement',fontsize = fs*1.5)
    #bboxa = dict(boxstyle='square,pad=0', fc='blanchedalmond',ec='none', alpha=0.5)
    #texta = "\nRMS {:0.2f} um\n".format(rmsa)+"\nPV {:0.2f} um\n".format(pva)
    axa.text(14.5, 19,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs*0.85)
    axa.text(14.5, 20.5,"\nPV {:0.2f} um\n".format(pva), fontsize=fs*0.85)
    axa.tick_params(labelsize=ax_fs)
    
    # axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    # axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    # axa.set_title('First Mesurement',fontsize = fs*1.25)
    # bboxa = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axa.text(12, 19,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs,bbox = bboxa)
    # axa.text(12, 21,"\nPV {:0.2f} um\n".format(pva), fontsize=fs)
    # axa.tick_params(labelsize=ax_fs)
    
    axb.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axb.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axb.set_title('Second Mesurement',fontsize = fs*1.5)
    #bboxb = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    axb.text(14.5, 19,"\nRMS {:0.2f} um\n".format(rmsb), fontsize=fs*0.85)
    axb.text(14.5, 20.5,"\nPV {:0.2f} um\n".format(pvb), fontsize=fs*0.85)
    axb.tick_params(labelsize=ax_fs)
    
    # axb.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    # axb.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    # axb.set_title('Second Mesurement',fontsize = fs*1.25)
    # bboxb = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axb.text(12, 19,"\nRMS {:0.2f} um\n".format(rmsb), fontsize=fs,bbox = bboxb)
    # axb.text(12, 21,"\nPV {:0.2f} um\n".format(pvb), fontsize=fs)
    # axb.tick_params(labelsize=ax_fs)
    
    axs.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axs.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axs.set_title('Difference Between the Mesurements',fontsize = fs*1.5)
    #bboxb = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    axs.text(14.5, 19,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs*0.85)
    axs.text(14.5, 20.5,"\nPV {:0.2f} um\n".format(pvs), fontsize=fs*0.85)
    axs.tick_params(labelsize=ax_fs)
    
    # axs.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    # axs.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    # axs.set_title('Difference Between the Mesurements',fontsize = fs*1.25)
    # bboxs = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axs.text(12, 19,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs,bbox = bboxs)
    # axs.text(12, 21,"\nPV {:0.2f} um\n".format(pvs), fontsize=fs)
    # axs.tick_params(labelsize=ax_fs)
    
def FlatPlotTripleFET (da, dax,db,dbx,ds,dsx, title,cbar_title, colormap='Spectral_r',fs = 25, ax_fs=20,titlea = "First Measurement",titleb = "Second Measurement"):
    
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    extent_b = [-np.shape(db)[1]*dbx/2,np.shape(db)[1]*dbx/2,-np.shape(db)[0]*dbx/2,np.shape(db)[0]*dbx/2]

    
    fig, (axa,axb,axs) = plt.subplots(1,3,figsize = (50,15))
    
    fig.suptitle(title,fontsize = fs *2)
    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap)
    imb = axb.imshow(db,extent = extent_b,aspect = 'equal',cmap = colormap)
    ims = axs.imshow(ds,extent = extent_b,aspect = 'equal',cmap = colormap)
    
    '''
    bellow this is all because you can only take the robust PV of a square array because of
    how Zernike Polynomials work. So it makes a square array with all NaNs in the new space.
    '''
    da_xleng = da.shape[0]
    da_yleng = da.shape[1]
    
    if da_xleng > da_yleng:
        difxa = 0
        difya = da_xleng - da_yleng
      
    if da_xleng < da_yleng:
        difya = 0
        difxa = da_yleng - da_xleng
        
    if da_xleng == da_yleng:
        difxa = 0
        difya = 0
    
    da_square = np.pad(da,((0,difxa),(0,difya)),'constant',constant_values = 100000)
    da_square = np.where(da_square==100000, np.nan, da_square)

    
    rmsa = alsis.rms(da)
    pva = alsis.ptov(da)
    pvra = zern.ptov_r(da_square,N=35)
    
    db_xleng = db.shape[0]
    db_yleng = db.shape[1]
    
    if db_xleng > db_yleng:
        difxb = 0
        difyb = db_xleng - db_yleng
      
    if db_xleng < db_yleng:
        difyb = 0
        difxb = db_yleng - db_xleng
        
    if db_xleng == db_yleng:
        difxb = 0
        difyb = 0
    
    db_square = np.pad(db,((0,difxb),(0,difyb)),'constant',constant_values = 100000)
    db_square = np.where(db_square==100000, np.nan, db_square)

    
    rmsb = alsis.rms(db)
    pvb = alsis.ptov(db)
    pvrb = zern.ptov_r(db_square,N=35)
    
    ds_xleng = ds.shape[0]
    ds_yleng = ds.shape[1]
    
    if ds_xleng > ds_yleng:
        difxs = 0
        difys = ds_xleng - ds_yleng
      
    if ds_xleng < ds_yleng:
        difys = 0
        difxs = ds_yleng - ds_xleng
        
    if ds_xleng == ds_yleng:
        difxs = 0
        difys = 0
    
    ds_square = np.pad(ds,((0,difxs),(0,difys)),'constant',constant_values = 100000)
    ds_square = np.where(ds_square==100000, np.nan, ds_square)

    
    rmss = alsis.rms(ds)
    pvs = alsis.ptov(ds)
    pvrs = zern.ptov_r(ds_square,N=35)
    
    cbara = plt.colorbar(ima)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    cbarb = plt.colorbar(imb)
    cbarb.set_label(cbar_title, fontsize=fs)
    cbarb.ax.tick_params(labelsize=fs*0.75)
    cbars = plt.colorbar(ims)
    cbars.set_label(cbar_title, fontsize=fs)
    cbars.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.set_title(titlea,fontsize = fs*1.5)
    #bboxa = dict(boxstyle='square,pad=0', fc='blanchedalmond',ec='none', alpha=0.5)
    #texta = "\nRMS {:0.2f} um\n".format(rmsa)+"\nPV {:0.2f} um\n".format(pva)
    axa.text(25.5, 48,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs*0.85)
    axa.text(25.5, 52,"\nPVr {:0.2f} um\n".format(pvra), fontsize=fs*0.85)
    axa.tick_params(labelsize=ax_fs)
    
    # axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    # axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    # axa.set_title('First Mesurement',fontsize = fs*1.25)
    # bboxa = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axa.text(12, 19,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs,bbox = bboxa)
    # axa.text(12, 21,"\nPV {:0.2f} um\n".format(pva), fontsize=fs)
    # axa.tick_params(labelsize=ax_fs)
    
    axb.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axb.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axb.set_title(titleb,fontsize = fs*1.5)
    #bboxb = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    axb.text(25.5, 48,"\nRMS {:0.2f} um\n".format(rmsb), fontsize=fs*0.85)
    axb.text(25.5, 52,"\nPVr {:0.2f} um\n".format(pvrb), fontsize=fs*0.85)
    axb.tick_params(labelsize=ax_fs)
    
    # axb.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    # axb.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    # axb.set_title('Second Mesurement',fontsize = fs*1.25)
    # bboxb = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axb.text(12, 19,"\nRMS {:0.2f} um\n".format(rmsb), fontsize=fs,bbox = bboxb)
    # axb.text(12, 21,"\nPV {:0.2f} um\n".format(pvb), fontsize=fs)
    # axb.tick_params(labelsize=ax_fs)
    
    axs.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axs.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axs.set_title('Difference',fontsize = fs*1.5)
    #bboxb = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    axs.text(25.5, 48,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs*0.85)
    axs.text(25.5, 52,"\nPVr {:0.2f} um\n".format(pvrs), fontsize=fs*0.85)
    axs.tick_params(labelsize=ax_fs)
    
    # axs.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    # axs.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    # axs.set_title('Difference Between the Mesurements',fontsize = fs*1.25)
    # bboxs = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axs.text(12, 19,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs,bbox = bboxs)
    # axs.text(12, 21,"\nPV {:0.2f} um\n".format(pvs), fontsize=fs)
    # axs.tick_params(labelsize=ax_fs)

   
def FlatPlotSmallFET (da, dax,zernterm,title,cbar_title, colormap='Spectral',fs = 25, ax_fs=20):
    
    '''
    plots a flat, its own zeritky 10th order fit, and the difference between them
    '''
    da_xleng = da.shape[0]
    da_yleng = da.shape[1]
    
    if da_xleng > da_yleng:
        difxa = 0
        difya = da_xleng - da_yleng
      
    if da_xleng < da_yleng:
        difya = 0
        difxa = da_yleng - da_xleng
        
    if da_xleng == da_yleng:
        difxa = 0
        difya = 0
    
    
    db = np.pad(da,((da_xleng,difxa+da_xleng+624),(da_yleng,difya+da_yleng)),'constant',constant_values = 100000)
    db = np.where(db==100000, np.nan, db)
    print(db.shape)
    c,db = zern.fitimg(db,N = zernterm)

    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    dbx = dax
    print(db.shape)
    db = db[da_xleng:2*da_xleng,da_yleng:2*da_yleng]
    print(db.shape)
    ds = da- db
    
    extent_b = [-np.shape(db)[1]*dbx/2,np.shape(db)[1]*dbx/2,-np.shape(db)[0]*dbx/2,np.shape(db)[0]*dbx/2]

    
    fig, (axa,axb,axs) = plt.subplots(1,3,figsize = (50,15))
    
    fig.suptitle(title,fontsize = fs *2)
    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap)
    imb = axb.imshow(db,extent = extent_b,aspect = 'equal',cmap = colormap)
    ims = axs.imshow(ds,extent = extent_b,aspect = 'equal',cmap = colormap)
    
    
    da_xleng = da.shape[0]
    da_yleng = da.shape[1]
    
    if da_xleng > da_yleng:
        difxa = 0
        difya = da_xleng - da_yleng
      
    if da_xleng < da_yleng:
        difya = 0
        difxa = da_yleng - da_xleng
        
    if da_xleng == da_yleng:
        difxa = 0
        difya = 0
    
    da_square = np.pad(da,((0,difxa),(0,difya)),'constant',constant_values = 100000)
    da_square = np.where(da_square==100000, np.nan, da_square)

    
    rmsa = alsis.rms(da)
    pva = alsis.ptov(da)
    pvra = zern.ptov_r(da_square,N=35)
    
    
    db_xleng = db.shape[0]
    db_yleng = db.shape[1]
    
    if db_xleng > db_yleng:
        difxb = 0
        difyb = db_xleng - db_yleng
      
    if db_xleng < db_yleng:
        difyb = 0
        difxb = db_yleng - db_xleng
        
    if db_xleng == db_yleng:
        difxb = 0
        difyb = 0
    
    db_square = np.pad(db,((0,difxb),(0,difyb)),'constant',constant_values = 100000)
    db_square = np.where(db_square==100000, np.nan, db_square)

    
    rmsb = alsis.rms(db)
    pvb = alsis.ptov(db)
    pvrb = zern.ptov_r(db_square,N=35)
    
    ds_xleng = ds.shape[0]
    ds_yleng = ds.shape[1]
    
    if ds_xleng > ds_yleng:
        difxs = 0
        difys = ds_xleng - ds_yleng
      
    if ds_xleng < ds_yleng:
        difys = 0
        difxs = ds_yleng - ds_xleng
        
    if ds_xleng == ds_yleng:
        difxs = 0
        difys = 0
    
    ds_square = np.pad(ds,((0,difxs),(0,difys)),'constant',constant_values = 100000)
    ds_square = np.where(ds_square==100000, np.nan, ds_square)

    
    rmss = alsis.rms(ds)
    pvs = alsis.ptov(ds)
    pvrs = zern.ptov_r(ds_square,N=35)
    
    cbara = plt.colorbar(ima)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    cbarb = plt.colorbar(imb)
    cbarb.set_label(cbar_title, fontsize=fs)
    cbarb.ax.tick_params(labelsize=fs*0.75)
    cbars = plt.colorbar(ims)
    cbars.set_label(cbar_title, fontsize=fs)
    cbars.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.set_title('Bonded Figure',fontsize = fs*1.5)
    #bboxa = dict(boxstyle='square,pad=0', fc='blanchedalmond',ec='none', alpha=0.5)
    #texta = "\nRMS {:0.2f} um\n".format(rmsa)+"\nPV {:0.2f} um\n".format(pva)
    axa.text(25.5, 56,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs*0.85)
    axa.text(25.5, 60,"\nPVr {:0.2f} um\n".format(pvra), fontsize=fs*0.85)
    axa.tick_params(labelsize=ax_fs)
    
    # axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    # axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    # axa.set_title('First Mesurement',fontsize = fs*1.25)
    # bboxa = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axa.text(12, 19,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs,bbox = bboxa)
    # axa.text(12, 21,"\nPV {:0.2f} um\n".format(pva), fontsize=fs)
    # axa.tick_params(labelsize=ax_fs)
    
    axb.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axb.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axb.set_title('20th Order Zerinke Fit of Figure',fontsize = fs*1.5)
    #bboxb = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    axb.text(25.5, 56,"\nRMS {:0.2f} um\n".format(rmsb), fontsize=fs*0.85)
    axb.text(25.5, 60,"\nPVr {:0.2f} um\n".format(pvrb), fontsize=fs*0.85)
    axb.tick_params(labelsize=ax_fs)
    
    # axb.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    # axb.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    # axb.set_title('Second Mesurement',fontsize = fs*1.25)
    # bboxb = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axb.text(12, 19,"\nRMS {:0.2f} um\n".format(rmsb), fontsize=fs,bbox = bboxb)
    # axb.text(12, 21,"\nPV {:0.2f} um\n".format(pvb), fontsize=fs)
    # axb.tick_params(labelsize=ax_fs)
    
    axs.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axs.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axs.set_title('Difference',fontsize = fs*1.5)
    #bboxb = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    axs.text(25.5, 56,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs*0.85)
    axs.text(25.5, 60,"\nPVr {:0.2f} um\n".format(pvrs), fontsize=fs*0.85)
    axs.tick_params(labelsize=ax_fs)
    
    # axs.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    # axs.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    # axs.set_title('Difference Between the Mesurements',fontsize = fs*1.25)
    # bboxs = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    # axs.text(12, 19,"\nRMS {:0.2f} um\n".format(rmss), fontsize=fs,bbox = bboxs)
    # axs.text(12, 21,"\nPV {:0.2f} um\n".format(pvs), fontsize=fs)
    # axs.tick_params(labelsize=ax_fs)
    
    
def FlatPlotFB2in (da,dax,db,dbx, title,cbar_title, colormap='Spectral',fs = 25, ax_fs=20):
    
    
    extent_a = [-np.shape(da)[1]*dax/2,np.shape(da)[1]*dax/2,-np.shape(da)[0]*dax/2,np.shape(da)[0]*dax/2]
    extent_b = [-np.shape(db)[1]*dbx/2,np.shape(db)[1]*dbx/2,-np.shape(db)[0]*dbx/2,np.shape(db)[0]*dbx/2]
    
    fig, (axa,axb) = plt.subplots(1,2,figsize = (50,15))
    
    fig.suptitle(title,fontsize = fs *2)
    ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap, vmin = -4, vmax = 3)
    imb = axb.imshow(db,extent = extent_b,aspect = 'equal',cmap = colormap, vmin = -4, vmax = 3)
    
    '''
    bellow this is all because you can only take the robust PV of a square array because of
    how Zernike Polynomials work. So it makes a square array with all NaNs in the new space.
    '''
    da_xleng = da.shape[0]
    da_yleng = da.shape[1]
    
    if da_xleng > da_yleng:
        difxa = 0
        difya = da_xleng - da_yleng
      
    if da_xleng < da_yleng:
        difya = 0
        difxa = da_yleng - da_xleng
        
    if da_xleng == da_yleng:
        difxa = 0
        difya = 0
    
    da_square = np.pad(da,((0,difxa),(0,difya)),'constant',constant_values = 100000)
    da_square = np.where(da_square==100000, np.nan, da_square)

    db_xleng = db.shape[0]
    db_yleng = db.shape[1]
    
    if db_xleng > db_yleng:
        difxb = 0
        difyb = db_xleng - db_yleng
      
    if db_xleng < db_yleng:
        difyb = 0
        difxb = db_yleng - db_xleng
        
    if db_xleng == db_yleng:
        difxb = 0
        difyb = 0
    
    db_square = np.pad(db,((0,difxb),(0,difyb)),'constant',constant_values = 100000)
    db_square = np.where(db_square==100000, np.nan, db_square)

    
    rmsa = alsis.rms(da)
    #pva = alsis.ptov(da)
    pva = zern.ptov_r(da_square,N=35)
    rmsb = alsis.rms(db)
    #pvb = alsis.ptov(db)
    pvb = zern.ptov_r(db_square,N=35)
    
    cbara = plt.colorbar(ima)
    cbara.set_label(cbar_title, fontsize=fs)
    cbara.ax.tick_params(labelsize=fs*0.75)
    cbarb = plt.colorbar(imb)
    cbarb.set_label(cbar_title, fontsize=fs)
    cbarb.ax.tick_params(labelsize=fs*0.75)
    
    axa.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axa.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axa.set_title('Front',fontsize = fs*1.5)
    #bboxa = dict(boxstyle='square,pad=0', fc='blanchedalmond',ec='none', alpha=0.5)
    #texta = "\nRMS {:0.2f} um\n".format(rmsa)+"\nPV {:0.2f} um\n".format(pva)
    axa.text(14.5, 19,"\nRMS {:0.2f} um\n".format(rmsa), fontsize=fs)
    axa.text(14.5, 20.5,"\nPVr {:0.2f} um\n".format(pva), fontsize=fs)
    axa.tick_params(labelsize=ax_fs)
    
    axb.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    axb.set_ylabel('Axial Dimension (mm)',fontsize = fs)
    axb.set_title('Back',fontsize = fs*1.5)
    #bboxb = dict(boxstyle='square,pad=0', fc='blanchedalmond', ec='orange', alpha=0.5)
    axb.text(14.5, 19,"\nRMS {:0.2f} um\n".format(rmsb), fontsize=fs)
    axb.text(14.5, 20.5,"\nPVr {:0.2f} um\n".format(pvb), fontsize=fs)
    axb.tick_params(labelsize=ax_fs)
  
    
def ProfilometerOne(d,dx,title,cbar_title = 'Figure (um)', colormap='Spectral_r',fs = 10, ax_fs=20):
    '''
    Takes in 6 images with a common pixel spacing and shows all.

    Parameters
    ----------
    d_f1 : np array
        created by prof.construct_2D_profilometer_image
    dx : float
        pixel spacing in mm
    subs : List of lists of sub titles 
            example [['Front 1','Front 2','Front3 '],['Back 1','Back 2','Back 3']]
    title : TYPE
        DESCRIPTION.
    cbar_title : TYPE
        DESCRIPTION.
    colormap : TYPE, optional
        DESCRIPTION. The default is 'Spectral_r'.
    fs : font size, int, optional
        DESCRIPTION. The default is 25.
    ax_fs : TYPE, optional
        DESCRIPTION. The default is 20.

    Returns
    -------
    None.

    '''
    extent = [-(np.shape(d))[1]*dx/2,(np.shape(d))[1]*dx/2,-(np.shape(d))[0]*dx/2,(np.shape(d))[0]*dx/2]
    
    fig, (ax) = plt.subplots(1,1,figsize = (8,8))
   
    ax.set_title(title,fontsize = fs*1.5)

    im = ax.imshow(d,extent = extent,aspect = 'equal',cmap = colormap)
   
    # Create a single colorbar for all plots
    cbar = fig.colorbar(im, ax=ax, shrink=0.8, aspect=40)
    cbar.set_label(cbar_title, fontsize=fs)
    cbar.ax.tick_params(labelsize=fs*0.75)

    rms = alsis.rms(d)
    pv = alsis.ptov_q(d,95)
    ax.text(.99, 1.02,"\nRMS {:0.2f} um\n".format(rms), fontsize=fs, ha='right', va='top', transform=ax.transAxes)
    ax.text(.99, .99,"\nPV95 {:0.2f} um\n".format(pv), fontsize=fs, ha='right', va='top', transform=ax.transAxes)
    
    ax.set_xlabel('Azimuthal Dimension (mm)',fontsize = fs)
    ax.set_ylabel('Axial Dimension (mm)',fontsize = fs)
          
    
def ProfilometerSix(ds,dx,subs,title,cbar_title = 'Figure (um)', colormap='Spectral_r',fs = 10, ax_fs=20):
    '''
    Takes in 6 images with a common pixel spacing and shows all.

    Parameters
    ----------
    d_f1 : np array
        created by prof.construct_2D_profilometer_image
    dx : float
        pixel spacing in mm
    subs : List of lists of sub titles 
            example [['Front 1','Front 2','Front3 '],['Back 1','Back 2','Back 3']]
    title : TYPE
        DESCRIPTION.
    cbar_title : TYPE
        DESCRIPTION.
    colormap : TYPE, optional
        DESCRIPTION. The default is 'Spectral_r'.
    fs : font size, int, optional
        DESCRIPTION. The default is 25.
    ax_fs : TYPE, optional
        DESCRIPTION. The default is 20.

    Returns
    -------
    None.

    '''
    
    
    fig = plt.figure(figsize = (15,8))
    gs = fig.add_gridspec(2,3, hspace=0)
    axs = gs.subplots(sharex=True,sharey=True)
   
    fig.suptitle(title,fontsize = fs*2)
   
    extent = [-(np.shape(ds[0][0]))[1]*dx/2,(np.shape(ds[0][0]))[1]*dx/2,-(np.shape(ds[0][0]))[0]*dx/2,(np.shape(ds[0][0]))[0]*dx/2]

    # Find global min and max for consistent color scaling
    mins = []
    maxs =[]
    for i in [0,1]:
        for j in [0,1,2]:
            mins.append(np.nanmin(ds[i][j]))
            maxs.append(np.nanmax(ds[i][j]))
            
    vmin = min(mins)
    vmax = max(maxs)
       
    # Create image for the color bar to exist on not a great soliutionbut whatever
    im1 = axs[0,0].imshow(ds[0][0],extent = extent,aspect = 'equal',cmap = colormap, vmin=vmin, vmax=vmax)

    #main image draw loop
    for i in [0,1]:
        for j in [0,1,2]:
            axs[i,j].set_title(subs[i][j], fontsize=fs*1.25)
            axs[i,j].imshow(ds[i][j],extent = extent,aspect = 'equal',cmap = colormap, vmin=vmin, vmax=vmax)
   
    # Create a single colorbar for all plots
    cbar = fig.colorbar(im1, ax=axs, shrink=0.8, aspect=40)
    cbar.set_label(cbar_title, fontsize=fs)
    cbar.ax.tick_params(labelsize=fs*0.75)

    for i in [0,1]:
        for j in [0,1,2]:
            rms = alsis.rms(ds[i][j])
            pv = alsis.ptov_q(ds[i][j],95)
            axs[i,j].text(.99, 1.05,"\nRMS {:0.2f} um\n".format(rms), fontsize=fs, ha='right', va='top', transform=axs[i,j].transAxes)
            axs[i,j].text(.99, .99,"\nPV95 {:0.2f} um\n".format(pv), fontsize=fs, ha='right', va='top', transform=axs[i,j].transAxes)
        
def ProfilometerNine(ds,dx,subs,title,cbar_title = 'Figure (um)', colormap='Spectral_r',fs = 25, ax_fs=20):
    '''
    Takes in 9 images with a common pixel spacing and shows all.

    Parameters
    ----------
    d_f1 : np array
        created by prof.construct_2D_profilometer_image
    dx : float
        pixel spacing in mm
    subs : List of lists of sub titles 
            example [['Front 1','Front 2','Front3 '],['Back 1','Back 2','Back 3']]
    title : TYPE
        DESCRIPTION.
    cbar_title : TYPE
        DESCRIPTION.
    colormap : TYPE, optional
        DESCRIPTION. The default is 'Spectral_r'.
    fs : font size, int, optional
        DESCRIPTION. The default is 25.
    ax_fs : TYPE, optional
        DESCRIPTION. The default is 20.

    Returns
    -------
    None.

    '''
    
    
    fig = plt.figure(figsize = (30,30))
    gs = fig.add_gridspec(3,3, hspace=0)
    axs = gs.subplots(sharex=True,sharey=True)
    fig.suptitle(title,fontsize = fs*2)
   
    extent = [-(np.shape(ds[0][0]))[1]*dx/2,(np.shape(ds[0][0]))[1]*dx/2,-(np.shape(ds[0][0]))[0]*dx/2,(np.shape(ds[0][0]))[0]*dx/2]

    # Find global min and max for consistent color scaling
    mins = []
    maxs =[]
    for i in [0,1,2]:
        for j in [0,1,2]:
            mins.append(np.nanmin(ds[i][j]))
            maxs.append(np.nanmax(ds[i][j]))
            
    vmin = min(mins)
    vmax = max(maxs)
       
    # Create image for the color bar to exist on not a great soliutionbut whatever
    im1 = axs[0,0].imshow(ds[0][0],extent = extent,aspect = 'equal',cmap = colormap, vmin=vmin, vmax=vmax)

    #main image draw loop
    for i in [0,1,2]:
        for j in [0,1,2]:
            axs[i,j].set_title(subs[i][j], fontsize=fs*1.25)
            axs[i,j].imshow(ds[i][j],extent = extent,aspect = 'equal',cmap = colormap, vmin=vmin, vmax=vmax)
   
    # Create a single colorbar for all plots
    cbar = fig.colorbar(im1, ax=axs, shrink=0.8, aspect=40)
    cbar.set_label(cbar_title, fontsize=fs)
    cbar.ax.tick_params(labelsize=fs*0.75)

    for i in [0,1,2]:
        for j in [0,1,2]:
            rms = alsis.rms(ds[i][j])
            pv = alsis.ptov_q(ds[i][j],95)
            axs[i,j].text(.99, 1.05,"\nRMS {:0.2f} um\n".format(rms), fontsize=fs, ha='right', va='top', transform=axs[i,j].transAxes)
            axs[i,j].text(.99, .99,"\nPV95 {:0.2f} um\n".format(pv), fontsize=fs, ha='right', va='top', transform=axs[i,j].transAxes)
        
def FlatPlotTriplePoster (da, dax,db,dbx,ds,dsx, title,cbar_title, title1,title2,title3 = 'Difference Between the Measurements', colormap='Spectral_r',fs=40,ax_fs=44,st_fs=60,shared_color_scale=False,shared_color_scale_first_two=False,PV_zern = False,zern_num=35,save=False,save_title='set the title you idiot',vFrac=1,three_axial=True,auto_maxmin=True,vmax=1,vmin=-1):
    
    
    """
    Create three plots with optional shared color scaling.
    
    Parameters:
    -----------
    da, db, ds : array-like
        Input data arrays for the three plots
    dax, dbx, dsx : float
        Scale factors for the x-axis extents
    title : str
        Main title for the figure
    cbar_title : str
        Title for the colorbar
    title1, title2, title3 : str
        Titles for the individual subplots
    colormap : str, optional
        Colormap to use (default: 'Spectral_r')
    fs : int, optional
        Font size (default: 25)
    ax_fs : int, optional
        Axis label font size (default: 20)
    shared_color_scale : bool, optional
        If True, all plots will use the same color scale. If False, each plot will have its own scale. (default: True)
    PV_zern: bool
        If True the PV will appear as a PVr instead of PV95
    zern_num: int
        Number of terms in the Zernike aperoximation
    vFrac: float
        between 0 and 1 the fraction of the distance from the median to the exteme that the colormap is applied over 
    """
    # Calculate extents
    extent_a = [-np.shape(da)[1]*dax/2, np.shape(da)[1]*dax/2, -np.shape(da)[0]*dax/2, np.shape(da)[0]*dax/2]
    extent_b = [-np.shape(db)[1]*dbx/2, np.shape(db)[1]*dbx/2, -np.shape(db)[0]*dbx/2, np.shape(db)[0]*dbx/2]
    
    # Create figure and subplots
    fig, (axa, axb, axs) = plt.subplots(1, 3, figsize=(50, 20),layout='constrained')
    fig.suptitle(title, fontsize=fs*2)
    
    if shared_color_scale:
        
            if shared_color_scale_first_two:
                'not working yet'
                # Find global min and max for consistent color scaling
                vmin = min(np.nanmin(da), np.nanmin(db))
                vmax = max(np.nanmax(da), np.nanmax(db))
                
                # Create plots with shared color scaling
                ima = axa.imshow(da, extent=extent_a, cmap=colormap, vmin=vmin, vmax=vmax)
                imb = axb.imshow(db, extent=extent_b,  cmap=colormap, vmin=vmin, vmax=vmax)
                ims = axs.imshow(ds, extent=extent_b,  cmap=colormap)
                
                # Create a single colorbar for first two plots
                cbar = fig.colorbar(ims, ax=[axa, axb], shrink=0.8, aspect=30)
                cbar.set_label(cbar_title, fontsize=fs)
                cbar.ax.tick_params(labelsize=fs*0.75)
                
                cbars = plt.colorbar(ims, ax=axs)
                cbars.set_label(cbar_title, fontsize=fs)
                cbars.ax.tick_params(labelsize=fs*0.75)
                
            else: 
                if auto_maxmin:
                    # Find global min and max for consistent color scaling
                    vmin = min(np.nanmin(da), np.nanmin(db), np.nanmin(ds),-np.nanmax(da), -np.nanmax(db), -np.nanmax(ds))
                    vmax = max(np.nanmax(da), np.nanmax(db), np.nanmax(ds),-np.nanmin(da), -np.nanmin(db), -np.nanmin(ds))

                
                
                # Create plots with shared color scaling
                ima = axa.imshow(da, extent=extent_a, cmap=colormap, vmin=vmin, vmax=vmax)
                imb = axb.imshow(db, extent=extent_b,  cmap=colormap, vmin=vmin, vmax=vmax)
                ims = axs.imshow(ds, extent=extent_b,  cmap=colormap, vmin=vmin, vmax=vmax)
                
                # Create a single colorbar for all plots
                cbar = fig.colorbar(ims, ax=[axa, axb, axs], shrink=0.8, aspect=30)
                cbar.set_label(cbar_title, fontsize=ax_fs)
                cbar.ax.tick_params(labelsize=fs)

    
   
        
    else:
        # Create plots with individual but symetric color scaling
        
        outsidea = max(alsis.vminvmax_q(da,vFrac)[0],alsis.vminvmax_q(da,vFrac)[1]) 
        
        ima = axa.imshow(da,extent = extent_a,aspect = 'equal',cmap = colormap,vmin = -outsidea ,vmax = outsidea)

        outsideb = max(alsis.vminvmax_q(db,vFrac)[0],alsis.vminvmax_q(db,vFrac)[1]) 
        
        imb = axb.imshow(db,extent = extent_b,aspect = 'equal',cmap = colormap,vmin = -outsideb ,vmax = outsideb)
        
        outsides = max(alsis.vminvmax_q(ds,vFrac)[0],alsis.vminvmax_q(ds,vFrac)[1]) 
        
        ims = axs.imshow(ds,extent = extent_b,aspect = 'equal',cmap = colormap,vmin = -outsides ,vmax = outsides)
        
        # Create individual colorbars
        cbara = plt.colorbar(ima, ax=axa,shrink=0.8, aspect=30)
        cbara.set_label(cbar_title, fontsize=fs)
        cbara.ax.tick_params(labelsize=fs*0.75)
        
        cbarb = plt.colorbar(imb, ax=axb,shrink=0.8, aspect=30)
        cbarb.set_label(cbar_title, fontsize=fs)
        cbarb.ax.tick_params(labelsize=fs*0.75)
        
        cbars = plt.colorbar(ims, ax=axs,shrink=0.8, aspect=30)
        cbars.set_label(cbar_title, fontsize=fs)
        cbars.ax.tick_params(labelsize=fs*0.75)
    
   
    
    # Calculate statistics
    if PV_zern:
            
        da_xleng = da.shape[0]
        da_yleng = da.shape[1]
        
        if da_xleng > da_yleng:
            difxa = 0
            difya = da_xleng - da_yleng
          
        if da_xleng < da_yleng:
            difya = 0
            difxa = da_yleng - da_xleng
            
        if da_xleng == da_yleng:
            difxa = 0
            difya = 0
        
        da_square = np.pad(da,((0,difxa),(0,difya)),'constant',constant_values = 100000)
        da_square = np.where(da_square==100000, np.nan, da_square)
    
        
        rmsa = alsis.rms(da)
        pva = zern.ptov_r(da_square,N=zern_num)
        
        db_xleng = db.shape[0]
        db_yleng = db.shape[1]
        
        if db_xleng > db_yleng:
            difxb = 0
            difyb = db_xleng - db_yleng
            difxa = 0
            difya = da_xleng - da_yleng
          
        if db_xleng < db_yleng:
            difyb = 0
            difxb = db_yleng - db_xleng
            
        if db_xleng == db_yleng:
            difxb = 0
            difyb = 0
        
        db_square = np.pad(db,((0,difxb),(0,difyb)),'constant',constant_values = 100000)
        db_square = np.where(db_square==100000, np.nan, db_square)
    
        
        rmsb = alsis.rms(db)
        pvb = zern.ptov_r(db_square,N=zern_num)
        
        ds_xleng = ds.shape[0]
        ds_yleng = ds.shape[1]
        
        if ds_xleng > ds_yleng:
            difxs = 0
            difys = ds_xleng - ds_yleng
          
        if ds_xleng < ds_yleng:
            difys = 0
            difxs = ds_yleng - ds_xleng
            
        if ds_xleng == ds_yleng:
            difxs = 0
            difys = 0
        
        ds_square = np.pad(ds,((0,difxs),(0,difys)),'constant',constant_values = 100000)
        ds_square = np.where(ds_square==100000, np.nan, ds_square)
    
        
        rmss = alsis.rms(ds)
        pvs = zern.ptov_r(ds_square,N=zern_num)
    
    else:
        rmsa = alsis.rms(da)
        pva = alsis.ptov_q(da,95)
        rmsb = alsis.rms(db)
        pvb = alsis.ptov_q(db,95)
        rmss = alsis.rms(ds)
        pvs = alsis.ptov_q(ds,95)
    
    # Configure axes and labels
    axa.set_xlabel('Azimuthal Dimension (mm)', fontsize=ax_fs)
    axa.set_ylabel('Axial Dimension (mm)', fontsize=ax_fs)
    axa.set_title(title1, fontsize=st_fs)
    if PV_zern:
        axa.text(.97, .99,"   RMS {:0.2f} um/nPVz {:0.2f} um".format(rmsa,pva), fontsize=fs, ha='right', va='top', transform=axa.transAxes,bbox=dict(boxstyle="square,pad=0.2", 
                       facecolor="white",  
                       linewidth=0, 
                       alpha=1))
    else:
        axa.text(.97, .99,"   RMS {:0.2f} um \n PV95 {:0.2f} um".format(rmsa,pva), fontsize=fs, ha='right', va='top', transform=axa.transAxes,bbox=dict(boxstyle="square,pad=0.2", 
                       facecolor="white",  
                       linewidth=0, 
                       alpha=1))
    axa.tick_params(labelsize=ax_fs)
    
    axb.set_xlabel('Azimuthal Dimension (mm)', fontsize=ax_fs)
    
    axb.set_title(title2, fontsize=st_fs)
    if PV_zern:
        axb.text(.97, .99,"   RMS {:0.2f} um/nPVz {:0.2f} um".format(rmsb,pvb), fontsize=fs, ha='right', va='top', transform=axb.transAxes,bbox=dict(boxstyle="square,pad=0.2", 
                       facecolor="white",  
                       linewidth=0, 
                       alpha=1))
    else:
        axb.text(.97, .99,"   RMS {:0.2f} um \n PV95 {:0.2f} um".format(rmsb,pvb), fontsize=fs, ha='right', va='top', transform=axb.transAxes,bbox=dict(boxstyle="square,pad=0.2", 
                       facecolor="white",  
                       linewidth=0, 
                       alpha=1))
    axb.tick_params(labelsize=ax_fs)
    
    axs.set_xlabel('Azimuthal Dimension (mm)', fontsize=ax_fs)
    
    axs.set_title(title3, fontsize=st_fs)
    if PV_zern:
        axs.text(.97, .99,"   RMS {:0.2f} um/nPVz {:0.2f} um".format(rmss,pvs), fontsize=fs, ha='right', va='top', transform=axs.transAxes,bbox=dict(boxstyle="square,pad=0.2", 
                       facecolor="white",  
                       linewidth=0, 
                       alpha=1))
    else:
        axs.text(.97, .99,"   RMS {:0.2f} um \n PV95 {:0.2f} um".format(rmss,pvs), fontsize=fs, ha='right', va='top', transform=axs.transAxes,bbox=dict(boxstyle="square,pad=0.2", 
                       facecolor="white",  
                       linewidth=0, 
                       alpha=1))
    axs.tick_params(labelsize=ax_fs)
    
    if three_axial:
        axs.set_ylabel('Axial Dimension (mm)', fontsize=ax_fs)
        axb.set_ylabel('Axial Dimension (mm)', fontsize=ax_fs)
    
    if save:
        'dosent work'
        print('saving')
        plt.savefig(save_title)
        
def simp(string,title,savestring,savetrue=False):
    ss = string.encode('unicode_escape').decode('utf-8')
    d,dx = metrology.readFlat4D_h5(ss)
    FlatPlotSingle(d,dx,title, "Figure(nm)")
    if savetrue:
        plt.savefig(savestring)
        
def testtest(string):
    print(string)
