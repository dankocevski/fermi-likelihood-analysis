#!/usr/bin/env python

print "\nLikelihood Analysis Tool"
print "Support Contact: Daniel Kocevski (daniel.kocevski@nasa.gov)\n"

# Wait a period of time before starting in order to not crash the asf/nsf disks at SLAC, but only if this is a batch job
import os
import random
import time

# maxRandomWait = 240
# job_id = os.environ.get('SLURM_JOB_ID')
# if job_id != None:
# 	waitTime = random.random() * maxRandomWait
# 	print "\nWaiting %i seconds before starting..." % waitTime
# 	time.sleep(waitTime)
# 	print "Proceeding.\n"

print "Importing modules..."
import subprocess
import astropy.io.fits as astro_fits
# import pyfits as astro_fits
import fileinput
import time
import sys
import glob
import numpy
import subprocess
from functools import wraps
import errno
import os
import signal
import matplotlib
matplotlib.use('Agg')
import matplotlib.pylab as plot
from matplotlib import dates as mdates
import matplotlib.colors as mcolors
import getpass
import make3FGLxml
import make4FGLxml
import traceback
import operator
from math import *
import numpy
import scipy
import commands
import traceback
import numpy
import skymaps
from astropy.table import Table

try:
	import aplpy
	from astropy.io import fits
	from astropy.wcs import WCS
except Exception, message:
	print message
	print traceback.format_exc()

import pickle
import pywcs
import shutil
import sqlite3
import datetime
from GtApp import GtApp
# import CountsMap
import PhotonMap
import DatabaseTools
import DatabaseToolsLIGO
import copy

from matplotlib.patches import Polygon
import matplotlib.ticker as mtick

from matplotlib.ticker import AutoMinorLocator
from matplotlib.ticker import MultipleLocator, FormatStrFormatter
import matplotlib.patches as mpatches
from matplotlib.path import Path
from matplotlib.cm import register_cmap, cmap_d

try:
	from UnbinnedAnalysis import *
	import BinnedAnalysis
	from UpperLimits import UpperLimits
	import IntegralUpperLimit as IUL	
	# import pyLikelihood
except:
	print '\nWarning: Fermi science tools not found. Skipping science tools imports!\n'

print "Done.\n"

import slurm

# Setting up global variables
global LikelihoodDirectory
global ResultsDirectory
global ScriptDirectory
global regionFile
global GW_database
global LIGODirectory
global ligoSourceNamePickle
# global ScratchDirectory

# Define the default home directory
LikelihoodDirectory = '/sdf/group/fermi/g/LCRepository/Likelihood'
LIGODirectory = '/sdf/group/fermi/user/kocevski/LIGO'
RepositoryDirectory = '/sdf/group/fermi/g/LCRepository/Repository'
LATBADirectory = '/sdf/group/fermi/g/LATBA'
# ScratchDirectory = '/sdf/scratch'

# Define the default results directory
ResultsDirectory = LikelihoodDirectory + "/Results"

# Define the script directory
ScriptDirectory = LikelihoodDirectory + '/Scripts'

# Define the region 
regionFile = LikelihoodDirectory + '/Catalogs/gll_psc_v16.reg'

# Define the LIGO source databases
database_lvem = LIGODirectory + '/db/Sources.db'
ligoSourceNamePickle = LIGODirectory + '/db/ligoSourceNames.p'

# Define the location of the bad gti files
GRBs_gti = LikelihoodDirectory + '/GTIs/nogrb.gti'
solarFlares_gti = LikelihoodDirectory + '/GTIs/nosolarflares.gti'

# Define the list of GRB and solar flares to exclude
GRBs ='/afs/slac/g/glast/users/omodei/GBMTRIGCAT-v2/DATA/GRB_075MEV_P8_SOURCE/GRB_075MEV_P8_SOURCE_jean.txt'
solarFlares = '/afs/slac/g/glast/users/omodei/SunMonitor_P8/SUN-ORB-TEST/SUN-ORB-TEST_jean.txt'

# Define external executables
datacat_executable = "datacat"
xrdcp_executable = "xrdcp"


##########################################################################################

def createBadGTIFilter(tmin, tmax, ra, dec, radius=12, verbose=True):	

	print "\nSearching for GRBs or Solar flares in GTI..."
	METs = []
	RAs = []
	Decs = []
	durations = []
	TSs = []

	# parse the file containing the solar flare IDs
	print '\nReading:\n%s' % solarFlares
	if os.path.isfile(solarFlares):

		# Loop through each line in the file
		for line in fileinput.input([solarFlares]):
			
			if '#' not in line:

				# Remove all commas
				line = line.replace(',','')

				# Extract the parameters of interest
				RA = float(line.split()[2])
				Dec = float(line.split()[3])
				MET = float(line.split()[4])
				duration = float(line.split()[6])
				TS = float(line.split()[7])

				RAs.append(RA)
				Decs.append(Dec)
				METs.append(MET)
				durations.append(duration)
				TSs.append(TS)

	# parse the file containing the solar flare IDs
	print '\nReading:\n%s' % GRBs
	if os.path.isfile(GRBs):

		# Loop through each line in the file
		for line in fileinput.input([GRBs]):
			
			if '#' not in line:

				# Remove all commas
				line = line.replace(',','')

				# Extract the parameters of interest
				RA = float(line.split()[2])
				Dec = float(line.split()[3])
				MET = float(line.split()[4])
				duration = float(line.split()[6])
				TS = float(line.split()[7])

				RAs.append(RA)
				Decs.append(Dec)
				METs.append(MET)
				durations.append(duration)
				TSs.append(TS)

	# Make sure everything is an numpy array
	RAs = numpy.array(RAs)
	Decs = numpy.array(Decs)
	METs = numpy.array(METs)
	durations = numpy.array(durations)

	# Find the angular seperation between all GRBs and solar flares and the center of the ROI
	seperations = angularSeperation(ra, dec, RAs, Decs)

	# index = numpy.where(((METs+durations >= tmin) & (METs+durations <= tmax) & (seperations <= radius)) | ((METs <= tmax) & (METs+durations >= tmax) & (seperations <= radius)))
	index_badGTIEntirelyContained = numpy.where((METs >= tmin) & (METs+durations <= tmax) & (seperations <= radius))[0]
	index_badGTIExtendsBeforeInterval = numpy.where((METs <= tmin) & (METs+durations >= tmin) & (METs+durations <= tmax) & (seperations <= radius))[0]
	index_badGTIExtendsAfterInterval = numpy.where((METs >= tmin) & (METs <= tmax) & (METs+durations >= tmax) & (seperations <= radius))[0]

	# Combine all of the bad GTIs
	index = numpy.concatenate((index_badGTIEntirelyContained, index_badGTIExtendsAfterInterval, index_badGTIExtendsBeforeInterval))
	index = numpy.unique(index)

	# Find all bad GTIs coincident in space and time
	print "\nBad GTIs found: %s" % len(index)
	for i in index:
		print METs[i], METs[i]+durations[i], durations[i]

	if len(index) == 0:
		return ''
		# pass

	else:

		filterString = ''
		badGTICounter = 1

		for i in index:
			# filterString = filterString + ' && (abs(START-(%s+%s)/2.)>(%s-%s)/2.)' % (METs[i], METs[i]+durations[i], METs[i]+durations[i], METs[i])
			filterString = filterString + ' && ( (abs(START-(%s+%s)/2.)>(%s-%s)/2.) || (angsep(RA_SUN,DEC_SUN,RA_ZENITH,DEC_ZENITH)>115) )' % (METs[i], METs[i]+durations[i], METs[i]+durations[i], METs[i])

		if verbose == True:
			print "\nFilter string:\n%s" % filterString

		return filterString


##########################################################################################

def extractFluxEstimation(like, source, emin=100, emax=1e5):

	# Extract the photon and energy flux
	try:
		photonFlux = like.flux(source, emin=emin, emax=emax)
		photonFluxError = like.fluxError(source, emin=emin, emax=emax)
		energyFlux = like.energyFlux(source, emin=emin, emax=emax)
		energyFluxError = like.energyFluxError(source, emin=emin, emax=emax)

	except:
		photonFlux = None
		photonFluxError = None
		energyFlux = None
		energyFluxError = None


	return photonFlux, photonFluxError, energyFlux, energyFluxError


##########################################################################################

def extractSpectralParameters(like, source, emin=100, emax=1e5):

	# Get the spectral type
	srcModel = like.model[source]
	spectralType = srcModel.__str__()

	# Extract the photon index
	if 'PowerLaw' in spectralType:
		try:
			Index = like.par_index(source, 'Index')
			photonIndex = like[Index].value()
			photonIndexError = like[Index].error()
		except:
			photonIndex = None
			photonIndexError = None

	# Extract the log parabola alpha and beta indicies
	elif 'LogParabola' in spectralType:	
		try:
			alpha_index = like.par_index(source, 'alpha')
			photonIndex = like[alpha_index].value()
			photonIndexError = like[alpha_index].error()
		except:
			photonIndex = None
			photonIndexError = None


	# Extract the PLSuperExpCutoff index1 index
	elif 'PLSuperExpCutoff' in spectralType:
		try:
			Index = like.par_index(source, 'Index1')
			photonIndex = like[Index].value()
			photonIndexError = like[Index].error()
		except:
			photonIndex = None
			photonIndexError = None

	else:
		print "Spectral model unrecognized:\n%s" % spectralType
		photonIndex = None
		photonIndexError = None


	return photonIndex, photonIndexError


##########################################################################################

def calculateProfileLikelihoodUpperLimits(like, source, emin=100, emax=1e5):
	"""Calculate profile likelihood upper limits"""

	srcModel = like.model[source]
	spectralType = srcModel.__str__()

	try:
		upperLimits = UpperLimits(like)
		upperLimits[source].compute()
		results = upperLimits[source].results

		# Store the photon flux upper limit
		photonFluxUpperLimit95 = results[0]

		# Convert the photon flux upper limit to an energy flux upper limit
		if 'PowerLaw' in spectralType:

			# Get the initial index for the source of interest
			index = like.par_index(source, 'Index')
			photonIndex = like[index].value()

			energyFluxUpperLimit95 = computeEnergyFlux(photonFluxUpperLimit95, photonIndex, emin=float(emin), emax=float(emax))

			# Format the output into a string
			energyFluxUpperLimit95 = energyFluxUpperLimit95

		elif 'LogParabola' or 'PLSuperExpCutoff' in spectralType:

			# Get the photon and energy flux estimates
			photonFlux_tmp = like.flux(source, emin=emin, emax=emax)
			energyFlux_tmp = like.energyFlux(source, emin=emin, emax=emax)


			if photonFlux_tmp != 0:
				
				# Get the ratio of energy flux to photon flux for this spectrum and energy range
				conversionFactor = energyFlux_tmp/photonFlux_tmp

				# Convert the photon flux upper limit to an energy flux upper limit
				energyFluxUpperLimit95 = photonFluxUpperLimit95 * conversionFactor

			else:

				# Set a default value if the energy flux conversation factor couldn't be estimated
				energyFluxUpperLimit95 = None


		else:
			print "Spectral model unrecognized:\n%s" % spectralType
			energyFluxUpperLimit95 = None


	except:
		photonFluxUpperLimit95 = None
		energyFluxUpperLimit95 = None

	return photonFluxUpperLimit95, energyFluxUpperLimit95


##########################################################################################

def calculateBayesianUpperLimits(like, source, emin=100, emax=1e5):
	"""Calculate Bayesian upper limits"""

	srcModel = like.model[source]
	spectralType = srcModel.__str__()
	# print(spectralType)

	# Calculate the photon flux upper limit
	photonFluxUpperLimit95, results = IUL.calc_int(like, source, cl=0.95, freeze_all=True)

	# Convert the photon flux upper limit to an energy flux upper limit
	if 'PowerLaw' in spectralType:

		# Get the initial index for the source of interest
		index = like.par_index(source, 'Index')
		photonIndex = like[index].value()

		energyFluxUpperLimit95 = computeEnergyFlux(photonFluxUpperLimit95, photonIndex, emin=float(emin), emax=float(emax))

		# Format the output into a string
		energyFluxUpperLimit95 = energyFluxUpperLimit95

	elif 'LogParabola' or 'PLSuperExpCutoff' in spectralType:

		# Get the photon and energy flux estimates 
		photonFlux_tmp = like.flux(source, emin=emin, emax=emax)
		energyFlux_tmp = like.energyFlux(source, emin=emin, emax=emax)

		if photonFlux_tmp != 0:
			
			# Get the ratio of energy flux to photon flux for this spectrum and energy range
			conversionFactor = energyFlux_tmp/photonFlux_tmp

			# Convert the photon flux upper limit to an energy flux upper limit
			energyFluxUpperLimit95 = photonFluxUpperLimit95 * conversionFactor

		else:

			# Set a default value if the energy flux conversation factor couldn't be estimated
			energyFluxUpperLimit95 = None

	else:

		print "Spectral model unrecognized:\n%s" % spectralType
		energyFluxUpperLimit95 = None


	return photonFluxUpperLimit95, energyFluxUpperLimit95

##########################################################################################

def setSpectralIndexValue(like, source_name, index_catalogValue):

	srcModel = like.model[source_name]
	spectralType = srcModel.__str__()

	print "\nSpectral type: %s" % spectralType
			
	# Set the parameters back to their catalog values for the upper limit calculation
	if 'PowerLaw' in spectralType:

		print "Photon index (catalog) = %s" % index_catalogValue

		like.model[source_name].src.spectrum().setParam('Index', index_catalogValue)

	elif 'LogParabola' in spectralType:

		alpha_catalogValue = index_catalogValue[0]
		beta_catalogValue = index_catalogValue[1]

		print "Photon index alpha (catalog) = %s" % alpha_catalogValue
		print "Photon index beta (catalog) = %s" % beta_catalogValue

		like.model[source_name].src.spectrum().setParam('alpha', alpha_catalogValue)
		like.model[source_name].src.spectrum().setParam('beta', beta_catalogValue)

	elif 'PLSuperExpCutoff' in spectralType:	

		index1_catalogValue = index_catalogValue[0]
		index2_catalogValue = index_catalogValue[1]

		print "Photon index 1 (catalog) = %s" % index1_catalogValue
		print "Photon index 2 (catalog) = %s" % index2_catalogValue

		like.model[source_name].src.spectrum().setParam('Index1', index1_catalogValue)
		like.model[source_name].src.spectrum().setParam('Index2', index2_catalogValue)


	return like

##########################################################################################

def extractVariableSources(like):

	# Get the list of sources in the ROI
	source_names = like.sourceNames()

	# Create a list to store the variable sources
	variable_sources = []

	# Loop through each source in the ROI and determine if it has a free normalization
	for source_name in source_names:
	
		# Extract the spectral type of the source of interest. There has to be a better way of doing this!
		srcModel = like.model[source_name]
		spectralType = srcModel.__str__()
	
		if 'PowerLaw2' in spectralType:		

				# Get the index for the prefactor for the source
				parameterIndex = like.par_index(source_name, 'Integral')

		elif 'PowerLaw' in spectralType:		

				# Get the index for the prefactor for the source
				parameterIndex = like.par_index(source_name, 'Prefactor')

		elif 'LogParabola' in spectralType:	

				# Get the index for the norm for the source
				parameterIndex = like.par_index(source_name, 'norm')


		elif 'PLSuperExpCutoff' in spectralType:	

				# Get the index for the norm for the source of interest
				parameterIndex = like.par_index(source_name, 'Prefactor')

		normalization_parameter = like[parameterIndex]

		if 'fixed' not in normalization_parameter.__str__():
			variable_sources.append(source_name)

	return variable_sources
			

##########################################################################################

def getSpectralIndexValue(like, source_name):

	# sourceNames = like.model.srcNames
	# if len(sourceNames[0]) == 18:
	# 	source_name = source_name + ' '

	# Extract the spectral type of the source of interest. There has to be a better way of doing this!
	srcModel = like.model[source_name]
	spectralType = srcModel.__str__()

	if 'PowerLaw2' in spectralType:		

			# Get the initial prefactor for the source of interest
			integral_parameterIndex = like.par_index(source_name, 'Integral')
			integral_catalogValue = like[integral_parameterIndex].value()

			# Get the initial index for the source of interest
			index_parameterIndex = like.par_index(source_name, 'Index')
			index_catalogValue = like[index_parameterIndex].value()

	elif 'PowerLaw' in spectralType:		

			# Get the initial prefactor for the source of interest
			prefactor_parameterIndex = like.par_index(source_name, 'Prefactor')
			prefactor_catalogValue = like[prefactor_parameterIndex].value()

			# Get the initial index for the source of interest
			index_parameterIndex = like.par_index(source_name, 'Index')
			index_catalogValue = like[index_parameterIndex].value()

	elif 'LogParabola' in spectralType:	

			# Get the initial norm for the source of interest
			norm_parameterIndex = like.par_index(source_name, 'norm')
			norm_catalogValue = like[norm_parameterIndex].value()

			# Get the initial alpha index for the source of interest
			alpha_parameterIndex = like.par_index(source_name, 'alpha')
			alpha_catalogValue = like[alpha_parameterIndex].value()

			# Get the initial alpha index for the source of interest
			beta_parameterIndex = like.par_index(source_name, 'beta')
			beta_catalogValue = like[beta_parameterIndex].value()
			
			# Store the two indices inside a list
			index_catalogValue = [alpha_catalogValue, beta_catalogValue]

	elif 'PLSuperExpCutoff' in spectralType:	

			# Get the initial norm for the source of interest
			Prefactor_parameterIndex = like.par_index(source_name, 'Prefactor')
			Prefactor_catalogValue = like[Prefactor_parameterIndex].value()

			# Get the initial alpha index for the source of interest
			Index1_parameterIndex = like.par_index(source_name, 'Index1')
			Index1_catalogValue = like[Index1_parameterIndex].value()

			# Get the initial alpha index for the source of interest
			Index2_parameterIndex = like.par_index(source_name, 'Index2')
			Index2_catalogValue = like[Index2_parameterIndex].value()

			# Store the two indices inside a list
			index_catalogValue = [Index1_catalogValue, Index2_catalogValue]


	return index_catalogValue


##########################################################################################

def isSpectralIndexAtBounds(like, source_name, upper_bound=5, lower_bound=0, margin=0.1):

	print "\nChecking if spectral index value is at fitting bounds..."

	index_catalogValue = getSpectralIndexValue(like, source_name)

	if hasattr(index_catalogValue, '__iter__') == True:
		index_catalogValue = index_catalogValue[0]

	if abs(index_catalogValue-upper_bound) <= margin:
		print "Photon index at upper bound."
		return True

	elif abs(index_catalogValue-lower_bound) <= margin:
		print "Photon index at lower bound."
		return True

	else:
		return False


##########################################################################################

def freezeSpectralNormalization(like, source_name):

	# Extract the spectral type of the source of interest. There has to be a better way of doing this!
	srcModel = like.model[source_name]
	spectralType = srcModel.__str__()

	# Extract the catalog parameter value for the source of interest
	if 'PowerLaw2' in spectralType:		

		# Get the initial prefactor for the source of interest
		integral_parameterIndex = like.par_index(source_name, 'Integral')
		integral_catalogValue = like[integral_parameterIndex].value()

		# Make sure the candidate source is set free (the source of interest normalization should never be fixed)
		like.freeze(integral_parameterIndex)


	elif 'PowerLaw' in spectralType:		

		# Get the initial prefactor for the source of interest
		prefactor_parameterIndex = like.par_index(source_name, 'Prefactor')
		prefactor_catalogValue = like[prefactor_parameterIndex].value()

		# Make sure the candidate source is set free (the source of interest normalization should never be fixed)
		like.freeze(prefactor_parameterIndex)


	elif 'LogParabola' in spectralType:	

		# Get the initial norm for the source of interest
		norm_parameterIndex = like.par_index(source_name, 'norm')
		norm_catalogValue = like[norm_parameterIndex].value()

		# Make sure the candidate source is set free (the source of interest should never be fixed)
		like.freeze(norm_parameterIndex)


	elif 'PLSuperExpCutoff' in spectralType:	

		# Get the initial norm for the source of interest
		Prefactor_parameterIndex = like.par_index(source_name, 'Prefactor')
		Prefactor_catalogValue = like[Prefactor_parameterIndex].value()

		# Make sure the candidate source is set free (the source of interest should never be fixed)
		like.freeze(Prefactor_parameterIndex)

	return like

##########################################################################################

def thawSpectralNormalization(like, source_name):

	# Extract the spectral type of the source of interest. There has to be a better way of doing this!
	srcModel = like.model[source_name]
	spectralType = srcModel.__str__()

	# Extract the catalog parameter value for the source of interest
	if 'PowerLaw2' in spectralType:		

		# Get the initial prefactor for the source of interest
		integral_parameterIndex = like.par_index(source_name, 'Integral')
		integral_catalogValue = like[integral_parameterIndex].value()

		# Make sure the candidate source is set free (the source of interest normalization should never be fixed)
		like.thaw(integral_parameterIndex)


	elif 'PowerLaw' in spectralType:		

		# Get the initial prefactor for the source of interest
		prefactor_parameterIndex = like.par_index(source_name, 'Prefactor')
		prefactor_catalogValue = like[prefactor_parameterIndex].value()

		# Make sure the candidate source is set free (the source of interest normalization should never be fixed)
		like.thaw(prefactor_parameterIndex)


	elif 'LogParabola' in spectralType:	

		# Get the initial norm for the source of interest
		norm_parameterIndex = like.par_index(source_name, 'norm')
		norm_catalogValue = like[norm_parameterIndex].value()

		# Make sure the candidate source is set free (the source of interest should never be fixed)
		like.thaw(norm_parameterIndex)


	elif 'PLSuperExpCutoff' in spectralType:	

		# Get the initial norm for the source of interest
		Prefactor_parameterIndex = like.par_index(source_name, 'Prefactor')
		Prefactor_catalogValue = like[Prefactor_parameterIndex].value()

		# Make sure the candidate source is set free (the source of interest should never be fixed)
		like.thaw(Prefactor_parameterIndex)

	return like

##########################################################################################

def thawSpectralIndex(like, source_name):

	# Extract the spectral type of the source of interest. There has to be a better way of doing this!
	srcModel = like.model[source_name]
	spectralType = srcModel.__str__()
	# print(spectralType)

	# Extract the catalog parameter value for the source of interest
	if 'PowerLaw2' in spectralType:		

			# Get the initial prefactor for the source of interest
			integral_parameterIndex = like.par_index(source_name, 'Integral')
			integral_catalogValue = like[integral_parameterIndex].value()

			# Get the initial index for the source of interest
			index_parameterIndex = like.par_index(source_name, 'Index')
			index_catalogValue = like[index_parameterIndex].value()

			# freeze the alpha and beta indicies
			like.thaw(index_parameterIndex)


	elif 'PowerLaw' in spectralType:		

			# Get the initial prefactor for the source of interest
			prefactor_parameterIndex = like.par_index(source_name, 'Prefactor')
			prefactor_catalogValue = like[prefactor_parameterIndex].value()

			# Get the initial index for the source of interest
			index_parameterIndex = like.par_index(source_name, 'Index')
			index_catalogValue = like[index_parameterIndex].value()

			# freeze the alpha and beta indicies
			like.thaw(index_parameterIndex)


	elif 'LogParabola' in spectralType:	

			# Get the initial norm for the source of interest
			norm_parameterIndex = like.par_index(source_name, 'norm')
			norm_catalogValue = like[norm_parameterIndex].value()

			# Get the initial alpha index for the source of interest
			alpha_parameterIndex = like.par_index(source_name, 'alpha')
			alpha_catalogValue = like[alpha_parameterIndex].value()

			# # Get the initial beta index for the source of interest
			# beta_parameterIndex = like.par_index(source_name, 'beta')
			# beta_catalogValue = like[beta_parameterIndex].value()

			# freeze the alpha and beta indicies
			like.thaw(alpha_parameterIndex)
			# like.thaw(beta_parameterIndex)

	elif 'PLSuperExpCutoff' in spectralType:	

			# Get the initial norm for the source of interest
			Prefactor_parameterIndex = like.par_index(source_name, 'Prefactor')
			Prefactor_catalogValue = like[Prefactor_parameterIndex].value()

			# Get the initial alpha index for the source of interest
			Index1_parameterIndex = like.par_index(source_name, 'Index1')
			Index1_catalogValue = like[Index1_parameterIndex].value()

			# # Get the initial beta index for the source of interest
			# Index2_parameterIndex = like.par_index(source_name, 'Index2')
			# Index2_catalogValue = like[Index2_parameterIndex].value()

			# freeze the alpha and beta indicies
			like.thaw(Index1_parameterIndex)
			# like.thaw(Index2_parameterIndex)

	return like

##########################################################################################

def freezeSpectralIndex(like, source_name):

	# Extract the spectral type of the source of interest. There has to be a better way of doing this!
	srcModel = like.model[source_name]
	spectralType = srcModel.__str__()

	# Extract the catalog parameter value for the source of interest
	if 'PowerLaw2' in spectralType:		

			# Get the initial prefactor for the source of interest
			integral_parameterIndex = like.par_index(source_name, 'Integral')
			integral_catalogValue = like[integral_parameterIndex].value()

			# Get the initial index for the source of interest
			index_parameterIndex = like.par_index(source_name, 'Index')
			index_catalogValue = like[index_parameterIndex].value()

			# freeze the alpha and beta indicies
			like.freeze(index_parameterIndex)


	elif 'PowerLaw' in spectralType:		

			# Get the initial prefactor for the source of interest
			prefactor_parameterIndex = like.par_index(source_name, 'Prefactor')
			prefactor_catalogValue = like[prefactor_parameterIndex].value()

			# Get the initial index for the source of interest
			index_parameterIndex = like.par_index(source_name, 'Index')
			index_catalogValue = like[index_parameterIndex].value()

			# freeze the alpha and beta indicies
			like.freeze(index_parameterIndex)


	elif 'LogParabola' in spectralType:	

			# Get the initial norm for the source of interest
			norm_parameterIndex = like.par_index(source_name, 'norm')
			norm_catalogValue = like[norm_parameterIndex].value()

			# Get the initial alpha index for the source of interest
			alpha_parameterIndex = like.par_index(source_name, 'alpha')
			alpha_catalogValue = like[alpha_parameterIndex].value()

			# Get the initial alpha index for the source of interest
			beta_parameterIndex = like.par_index(source_name, 'beta')
			beta_catalogValue = like[beta_parameterIndex].value()

			# freeze the alpha and beta indicies
			like.freeze(alpha_parameterIndex)
			like.freeze(beta_parameterIndex)

	elif 'PLSuperExpCutoff' in spectralType:	

			# Get the initial norm for the source of interest
			Prefactor_parameterIndex = like.par_index(source_name, 'Prefactor')
			Prefactor_catalogValue = like[Prefactor_parameterIndex].value()

			# Get the initial alpha index for the source of interest
			Index1_parameterIndex = like.par_index(source_name, 'Index1')
			Index1_catalogValue = like[Index1_parameterIndex].value()

			# Get the initial alpha index for the source of interest
			Index2_parameterIndex = like.par_index(source_name, 'Index2')
			Index2_catalogValue = like[Index2_parameterIndex].value()

			# freeze the alpha and beta indicies
			like.freeze(Index1_parameterIndex)
			like.freeze(Index2_parameterIndex)
			

	return like


##########################################################################################

def getCurrentMET():

	# Get the current time and the equivalent MET
	currentDateTime = datetime.datetime.utcnow()
	currentMET = computeMET(currentDateTime.year, currentDateTime.month, currentDateTime.day, currentDateTime.hour, currentDateTime.minute, currentDateTime.second)

	return currentMET

##########################################################################################

def getTimeSinceTrigger(MET):

	currentMET = getCurrentMET()
	timeSinceTrigger = currentMET - MET

	return timeSinceTrigger

##########################################################################################

# def Test():

	# filteredEvents = '/sdf/group/kipac/u/kocevski/Data3/Likelihood/Results/IceCube-161103/ft1_filtered_IceCube-161103.fits'
	# ft2file = '/sdf/group/kipac/u/kocevski/Data3/Likelihood/Results/IceCube-161103/ft2_IceCube-161103.fits'
	# expMap='/sdf/group/kipac/u/kocevski/Data3/Likelihood/Results/IceCube-161103/expmap_499856855_499900055_IceCube-161103.fits'
	# expCube='/sdf/group/kipac/u/kocevski/Data3/Likelihood/Results/IceCube-161103/ltcube_499856855_499900055_IceCube-161103.fits'
	# irfs='P8R3_TRANSIENT020_V2'

	# xmlModel = '/sdf/group/kipac/u/kocevski/Data3/Likelihood/Results/IceCube-161103/Model_IceCube-161103.xml'

	# print "obs = UnbinnedObs(\'%s\', \'%s\', expMap=\'%s\', expCube=\'%s\', irfs=\'%s\')" % (filteredEvents, ft2file, expMap, expCube, irfs)	
	# obs = UnbinnedObs(filteredEvents, ft2file, expMap='/sdf/group/kipac/u/kocevski/Data3/Likelihood/Results/IceCube-161103/expmap_499856855_499900055_IceCube-161103.fits', expCube='/sdf/group/kipac/u/kocevski/Data3/Likelihood/Results/IceCube-161103/ltcube_499856855_499900055_IceCube-161103.fits', irfs='P8R3_TRANSIENT020_V2')

	# print "\nObservation Summary:"
	# print obs

	# print "\nlike = UnbinnedAnalysis(obs, \'%s\', optimizer='MINUIT')" % (xmlModel)				
	# like = UnbinnedAnalysis(obs, '/sdf/group/kipac/u/kocevski/Data3/Likelihood/Results/IceCube-161103/Model_IceCube-161103.xml', optimizer='MINUIT')

	# print "\nLikelihood Object:"
	# print like

##########################################################################################

def convertGBMCoordinates(ra_hr, ra_min, ra_sec, dec_deg, dec_min,dec_sec ):

	RAs = 360 * (ra_hr + ((ra_min + ra_sec/60)/60.))/24. 

	negativeValuesIndex = numpy.where(dec_deg < 0)

	Decs = numpy.abs(dec_deg) + (dec_min + dec_sec/60)/60.

	Decs[negativeValuesIndex] *= -1

	return RAs, Decs

##########################################################################################

def computeMET(year, month, day, hour, minutes, seconds):

	year = int(year)
	month = int(month)
	day = int(day)
	hour = int(hour)
	minutes = int(minutes)
	seconds_float = float(seconds)

	if seconds_float > 1:
		seconds_int = int(seconds_float)
		fractionalSeconds = seconds_float % seconds_int
	else:
		seconds_int = 0
		fractionalSeconds = seconds_float

	date1 = datetime.datetime(year, month, day, hour , minutes , seconds_int)
	metdate = datetime.datetime(2001, 1, 1,0,0,0)
	difference=date1-metdate
	MET=(difference).days*86400.+(difference).seconds
	if year>2005: MET+=1 # 2005 leap second
	if year>2008: MET+=1 # 2008 leap second
	if (month >= 7 and year == 2012) or (year > 2012): MET+=1 # 2012 leap second
	if (month >= 7 and year == 2015) or (year > 2015): MET+=1 # 2015 leap second
	if year>2016: MET+=1 # 2016 leap second

	MET = MET + fractionalSeconds

	return MET

##########################################################################################

def computeDate(MET):

    if MET>252460801: MET=MET-1 # 2008 leap second
    if MET>157766400: MET=MET-1 # 2005 leap second
    if MET>362793601: MET=MET-1 # 2012 leap second
    if MET>457401601: MET=MET-1 # 2015 leap second
    if MET>504921601: MET=MET-1 # 2016 leap second
    metdate  = datetime.datetime(2001, 1, 1,0,0,0)
    dt=datetime.timedelta(seconds=MET)
    date=metdate + dt
    yy=date.year
    mm=date.month
    dd=date.day
    hr=date.hour
    mi=date.minute
    ss=date.second
    fff=(float(ss+60.*mi+3600.*hr)/86.4)/1000.0

    return date, fff

##########################################################################################

def computeMJD(MET, returnFraction=True):

	# Get the date and fraction of day for the given MET
	date, fraction = computeDate(MET)

	# Calculate the number of days since January 1, 4713 BC
	# JD = date.toordinal() + 1721424.5
	JD = date.toordinal() + 1721425

	# Calculate the number of days since November 17, 1858
	# MJD = JD - 2400000.5
	MJD = JD - 2400001

	if returnFraction == True:
		MJD = MJD + fraction

	return MJD

##########################################################################################

def computeMETs(dates, times):

	METs = []
	for date, time in zip(dates, times):

		year = date.split('-')[0]
		month = date.split('-')[1]
		day = date.split('-')[2]

		hour = time.split(':')[0]
		minutes = time.split(':')[1]
		seconds = time.split(':')[2]

		year = int(year)
		month = int(month)
		day = int(day)
		hour = int(hour)
		minutes = int(minutes)
		seconds_float = float(seconds)

		if seconds_float > 1:
			seconds_int = int(seconds_float)
			fractionalSeconds = seconds_float % seconds_int
		else:
			seconds_int = 0
			fractionalSeconds = seconds_float

		date1 = datetime.datetime(year,month, day, hour , minutes , seconds_int)
		metdate = datetime.datetime(2001, 1, 1,0,0,0)
		difference=date1-metdate
		MET=(difference).days*86400.+(difference).seconds
		if year>2005: MET+=1 # 2005 leap second
		if year>2008: MET+=1 # 2008 leap second
		if (month >= 7 and year == 2012) or (year > 2012): MET+=1 # 2012 leap second
		if (month >= 7 and year == 2015) or (year > 2015): MET+=1 # 2015 leap second
		if year>2016: MET+=1 # 2016 leap second

		MET = MET + fractionalSeconds

		METs.append(MET)

	return METs

##########################################################################################

def addSourceToDatabase(database, dateName, objectID, UTC_Date, UTC_Time, MET, ligoSkymap, distMean, distSTD, dataAvailability='0%', analysisStatus='Awaiting Data', instantaneousCoverage='NA', timeToFullCoverage='NA', NumberOfCandidates_TS16='NA', NumberOfCandidates_TS25='NA', nsize='128'):

	print '\nOpening database: %s' % database

	try:
		# Initilize the database connection
		connection = None
		connection = sqlite3.connect(database)

		# Create the cursor object
		cursor = connection.cursor()

		# Create the insert command

		insertCommand = 'INSERT INTO Sources VALUES(\'%s\', \'%s\', \'%s\', \'%s\', \'%s\', \'%s\', \'%s\', \'%s\', \'%s\', \'%s\', \'%s\', \'%s\', \'%s\', \'%s\', \'%s\')' % (dateName, objectID, UTC_Date, UTC_Time, str(MET), dataAvailability, analysisStatus, instantaneousCoverage, timeToFullCoverage, NumberOfCandidates_TS16, NumberOfCandidates_TS25, ligoSkymap, distMean, distSTD, nsize)

		# execute the insertCommand
		print insertCommand
		cursor.execute(insertCommand)
		connection.commit()

		# Close the database connection
		connection.close()

	except Exception, message:
		print message
		print traceback.format_exc()
		print "Database update failed."

##########################################################################################

def updateDatabase(database, dateName, key, value):

	print '\nOpening database: %s' % database

	try:
		# Initilize the database connection
		connection = None
		connection = sqlite3.connect(database)

		# Create the cursor object
		cursor = connection.cursor()

		# Create the insert command
		updateCommand = 'UPDATE Sources SET %s = \'%s\' WHERE dateName = \'%s\'' % (key, value, dateName);

		# execute the insertCommand
		print updateCommand
		cursor.execute(updateCommand)
		connection.commit()

		# Close the database connection
		connection.close()

	except Exception, message:
		print message
		print traceback.format_exc()
		print "Database update failed"

##########################################################################################

def findClusters(RA, Dec, data=None, dataMinimum=None, searchRadius=12, clusterMemberCut=1, showPlot=False, verbose=False):

	# Initilize the dictionary to contain the cluster information
	clusters = {}

	# Find the coordinates with data above some value
	index = numpy.where(data > dataMinimum)

	if len(index) == 0:
		print "No candidate sources found with results > %s." % tsMin
		return clusters

	else:

		# Select the coordinates above the data cutoff
		RA = RA[index]
		Dec = Dec[index]

		# Make copies of the coordinate arrays
		RA2 = numpy.array(RA)
		Dec2 = numpy.array(Dec)

		# Setup some defaults
		index = 0
		clusterNumber = 0

		# Loop through each data point and search for nearby points
		while len(RA2) > 0:
		
			# Calculate the seperation from between the first coordinate and every other coordinate	
			seperations = angularSeperation(RA2[0], Dec2[0], RA2, Dec2)

			# Replace any nan values with zeros
			seperations = numpy.nan_to_num(seperations)

			# Find the points within the search radius
			index_closest = numpy.where(seperations <= searchRadius)

			# Add the cluster center to the cluster dictionary, but only if the cluster is large enough
			numberOfClusterMembers = len(index_closest[0])
			if numberOfClusterMembers < clusterMemberCut:
				if verbose == True:
					print "Rejecting noise @ %s, %s" % (RA2[index_closest], Dec2[index_closest])

			else:

				# Increment the cluster number
				clusterNumber = clusterNumber + 1

				# Calculate the center of the cluster (this could be more sophisticated)
				ra_center = numpy.median(RA2[index_closest])
				dec_center = numpy.median(Dec2[index_closest])

				if verbose == True:
					print "Found cluster %s: [%s, %s]" % (clusterNumber, ra_center, dec_center)

				# Add the results to the results dictionary	
				clusters[clusterNumber] = [ra_center,dec_center]

			# Remove the cluster members from the array of coordinates and repeat
			RA2 = numpy.delete(RA2, index_closest)
			Dec2 = numpy.delete(Dec2, index_closest)

		# Display the results
		if showPlot == True:
			plot.scatter(RA, Dec)
			for key in clusters:
				plot.scatter(clusters[key][0], clusters[key][1], marker='+', s=100)
			plot.show()

		print "Found %s clusters." % clusterNumber
		for key in clusters.keys():
			print "Source %s: [%s, %s]" % (key, clusters[key][0], clusters[key][1])

		return clusters

##########################################################################################

def createOutputDirectory(sourceName, maxRandomWait=600):

	# Define the default home directory
	# LikelihoodDirectory = '/sdf/group/kipac/u/kocevski/Data3/Likelihood'

	# Define the default results directory
	# ResultsDirectory = "%s/Results" % (LikelihoodDirectory)

	# Use the working directory if the likelihood directory isn't available.
	# if(os.path.isdir(LikelihoodDirectory) == False):
	# 	LikelihoodDirectory = os.getcwd()

	# Check if the user has write access to this location.  If not, create a subdirectory in the currnet working directory
	if os.access(ResultsDirectory, os.W_OK) == False:

		# Set the output directory to the working directory
		print "*** Warning *** - results directory not writtable: %s" % ResultsDirectory
		OutputDirectory = os.getcwd() + '/%s' % sourceName
	else:
		# Set the output directory within the likelihood directory 
		OutputDirectory = "%s/%s" % (ResultsDirectory, sourceName)


	# Get the job id, if it exists
	job_id = os.environ.get('SLURM_JOB_ID')

	# Wait a period of time before starting in order to not crash the asf/nsf disks at SLAC, but only if this is a batch job
	if job_id != None:
		try:
			sourceNumber = int(sourceName.replace('Source'))
			waitTime = sourceNumber * 20
		except:
			waitTime = random.random() * maxRandomWait

		print "\nWaiting %i seconds before starting..." % waitTime
		time.sleep(waitTime)
		print "Proceeding."

		# Defind the temporary scratch directories
		Username = getpass.getuser()
		# ScratchDirectoryJobSpecific = "/sdf/scratch" + "/%s/%s" % (Username, job_id)
		ScratchDirectoryJobSpecific = "/lscratch" + "/%s/%s" % (Username, job_id)
		ScratchDirectory = ScratchDirectoryJobSpecific

		# Save the name of the original output directory
		OutputDirectory_NonScratch = OutputDirectory

		# Set the scratch directory to be the output directory
		OutputDirectory = ScratchDirectory

	# Create the output directory
	print "\nCreating custom output directory:\n%s" % OutputDirectory        
	cmd = "mkdir -p " + OutputDirectory
	os.system(cmd)

	# Check to see if this location has write access
	# print "Write access: %r" % os.access(OutputDirectory, os.W_OK)

	return OutputDirectory

##########################################################################################

def getkwarg(argument, default):

	if argument in kwargs:

		if type(default) == bool:
			argumentValue = BOOL(kwargs[argument])
		else:
			argumentValue = kwargs[argument]
	
	else:
		argumentValue = default

	return argumentValue

##########################################################################################

def jd_from_MET( met ):

	# Converts from MET to Julian Date
	julianDate = skymaps.JulianDate((skymaps.JulianDate_missionStart().seconds() + met)/skymaps.JulianDate.secondsPerDay)

	return julianDate

##########################################################################################    

def getSunPosition( met ):

	# Environment variable (you need FTOOLS installed and configured)
	# os.environ['TIMING_DIR']=os.path.join(os.environ['HEADAS'],"refdata")

	# Get the sun direction
	sun = skymaps.SolarSystem(skymaps.SolarSystem.SUN)
	SunSkyDir = sun.direction(jd_from_MET(met))

	return SunSkyDir

##########################################################################################

# def numericalenergyFlux_logParabola(photonFlux, norm, alpha, beta, Eb, emin=100, emax=10000, units='MeV'):

# 	E = numpy.logspace(numpy.log10(emin), numpy.log10(emax), 1000000)


# 	norm = 3.045e+00
# 	alpha = 2.101e+00
# 	beta = 8.615e-02
# 	Eb = 3.264e+02

# 	dNdE = norm * (E/Eb)**(-1*(alpha + beta + numpy.log(E/Eb)))

# 	photonFlux = numpy.trapz(dNdE, E)

# 	keV2erg =  1.60218e-9														# keV to erg

# 	EdNdE = N0 * (E/Eb)**(-1*(alpha + beta + numpy.log(E/Eb))) * keV2erg 	
# 	energyFlux = numpy.trapz(EdNdE, E)


# ##########################################################################################

# def numericalenergyFlux_powerlaw(photonFlux, N0, Eb, index, emin=100, emax=10000, units='MeV'):

# 	emin_keV = emin * 1000			# MeV to keV
# 	emax_keV = emax * 1000			# MeV to keV

# 	E = numpy.logspace(numpy.log10(emin_keV), numpy.log10(emax_keV), 1000000)

# 	N0 = 0.001848
# 	gamma = -2.057
# 	Eb = 100

# 	dNdE = N0 * (E/Eb)**gamma
# 	photonFlux = numpy.trapz(dNdE, E)				# photons cm-2 s-1

# 	keV2erg =  1.60218e-9							# keV to erg

# 	EdNdE = E * N0 * (E/Eb)**gamma * keV2erg		# erg cm-2 s-1				
# 	energyFlux = numpy.trapz(EdNdE, E)

# 	return energyFlux

##########################################################################################

def computeEnergyFlux(photonFlux, index, emin=100, emax=10000, units='MeV'):

	# Make sure everything is a float
	photonFlux = float(photonFlux)
	index = float(index)

	#print 'index= %s '
	if index == -2:
		index = -2.000001
	elif index == -1:
		index = -1.000001
		pass

	energyFlux = photonFlux*(1.+index)/(2+index)*(pow(emax,index+2)-pow(emin,index+2))/(pow(emax,index+1)-pow(emin,index+1))

	if 'erg' in units:
		
		# Return the energy flux in ergs
		return energyFlux * 1.60218e-6

	else:

		# Return the energy flux in MeV
		return energyFlux

##########################################################################################

def BOOL(string):

	if 'True' in string:
		return True
	else:
		return False

##########################################################################################

class timeoutError(Exception):
	pass

class timeout:

	def __init__(self, seconds=1, error_message='Timeout'):
		self.seconds = seconds
		self.error_message = error_message

	def handle_timeout(self, signum, frame):
		raise timeoutError(self.error_message)

	def __enter__(self):
		signal.signal(signal.SIGALRM, self.handle_timeout)
		signal.alarm(self.seconds)

	def __exit__(self, type, value, traceback):
		signal.alarm(0)

##########################################################################################

def angularSeperation(ra1,dec1,ra2,dec2):

	d1 = numpy.radians(90.-dec2)
	d2 = numpy.radians(90.-dec1)
	d3 = numpy.radians(ra2-ra1)

	seperation = numpy.cos(d1) * numpy.cos(d2)

	seperation += numpy.sin(d1) * numpy.sin(d2) * numpy.cos(d3)

	seperation = numpy.degrees( numpy.arccos(seperation))
	return seperation # in degrees

##########################################################################################

def getCatalogFluxValues(like):

	print 'Extracting catalog flux values...'
	Sources = like.sourceNames()
	catalogFluxValues = {}

	for source in Sources:

		if (('gll_iem' in source) or ('iso_source' in source)):
			print 'Skipping %s' % source
		else:
			fluxValue = like.flux(source)
			catalogFluxValues[source] = fluxValue

			print ' %s %s' % (source, fluxValue)

	return catalogFluxValues

##########################################################################################

def freezeAllSources(like, excludeSource=None, verbose=False):

	if excludeSource is not None:
		print '\nFreezing all point sources, except source of interest...'
	else:
		print '\nFreezing all point sources...'

	Sources = like.sourceNames()	
	for source in Sources:
		if source in excludeSource or 'EG_' in source or 'GAL_' in source:
			continue

		if verbose == True:
			print ' %s' % source

		parameters = like.freePars(source)

		# Freeze the parameter
		for parameter in parameters:
			parameterIndex = like.par_index(source,parameter.getName())
			like.freeze(parameterIndex)

	print '\nDone.'

	return like


##########################################################################################

def freeSourceParameters(like, srcname, TS=1, TSlim=0):

	"""Free source parameters depending on cataloged TS """

	#print "\n  >> Working on source %s with 2FGL_TS=%.1f, freeing its norm"%(srcname,TS)
	
	#src.isFree='yes' # change the flag
	#TSlim = 25 # this is the limit TS to free also the index


	# --- now THAW the normalization, free the index only if the TS>TSlim
	spec_type = getSpectralType(like,srcname)

	if(spec_type=="PowerLaw"):
		norm_idx = like.par_index(srcname,'Prefactor')
		spec_idx = like.par_index(srcname,'Index')

		like.thaw(norm_idx)

		par_val ={'Prefactor':like[norm_idx].value()}


		if(TS>TSlim):
			like.thaw(spec_idx)
			par_val ={'Prefactor':like[norm_idx].value(),
					  'Index':like[spec_idx].value()
					  }
			 

	elif(spec_type=="LogParabola"):
		norm_idx = like.par_index(srcname,'norm')
		spec_idx = like.par_index(srcname,'alpha')
		beta_idx = like.par_index(srcname,'beta')
	
		like.thaw(norm_idx)

		par_val ={'norm':like[norm_idx].value()}


		if(TS>TSlim):
			like.thaw(spec_idx)
			like.thaw(beta_idx)

			par_val ={'norm' : like[norm_idx].value(),
					  'alpha': like[spec_idx].value(),
					  'beta' : like[beta_idx].value()
					  }


	elif(spec_type=="PowerLaw2"):
		norm_idx = like.par_index(srcname,'Integral')
		spec_idx = like.par_index(srcname,'Index')

		like.thaw(norm_idx)
		par_val ={'Integral':like[norm_idx].value()}

		if(TS>TSlim):
			like.thaw(spec_idx)
			par_val ={'Integral': like[norm_idx].value(),
					  'Index'   : like[spec_idx].value()
					  }
			
			
	elif(spec_type=="ExpCutoff"):
		norm_idx = like.par_index[srcname,'Prefactor']
		spec_idx = like.par_index[srcname,'Index']

		like.thaw(norm_idx)
		par_val ={'Prefactor' : like[norm_idx].value()}


		if(TS>TSlim):
			like.thaw(spec_idx)
			par_val ={'Prefactor' : like[norm_idx].value(),
					  'Index'     : like[spec_idx].value()
					  }


	elif(spec_type=="PLSuperExpCutoff"):
		norm_idx = like.par_index(srcname,'Prefactor')
		spec_idx = like.par_index(srcname,'Index1')

		like.thaw(norm_idx)
	 
		par_val ={'Prefactor' : like[norm_idx].value()}
 

		if(TS>TSlim):
			like.thaw(spec_idx)

			par_val ={'Prefactor' : like[norm_idx].value(),
					  'Index1'    : like[spec_idx].value()
					  }

		
	else:
		
		print ">>FreeNextBrightSource::ERROR spectral model %s not defined"%(spec_type)

	# === return the parameter value before the fit
	return par_val

##########################################################################################

def getSpectralType(like,srcname):

	string = str(like[srcname])

	tok1 = string.find("Spectrum")
	tok2 = tok1+string[tok1:].find("\n")

	spec_type = string[tok1+10:tok2]

	if(spec_type!="PowerLaw2" and spec_type!="PowerLaw" and
		spec_type!="LogParabola" and  spec_type!="PLSuperExpCutoff"):

		print " ERROR >>getSpectralType:: spectrum `%s' not known for src %s" % (spec_type,srcname)
		sys.exit()

	return spec_type

##########################################################################################

def astro_query(options, store='store', verbose=True):
	command = "/afs/slac/u/gl/glast/astroserver/prod/astro"
	for item in options:
		if options[item] is not None:
			command += ' --%s %s' % (item, options[item])
	command += ' ' + store
	if verbose:
		print command
	subprocess.call(command, shell=True)
	for item in glob.glob('*_fix_checksums.sh'):
		os.remove(item)

##########################################################################################

def astro_getFT1(ra, dec, radius, tmin, tmax, emin=100., emax= 3e5, evclassname="Source", outfile='FT1.fits', verbose=True):
	options = {'event-sample' : 'P7_P202_ALL',
			   'output-ft1' : outfile,
			   'minEnergy' : emin,
			   'maxEnergy' : emax,
			   'minTimestamp' : tmin,
			   'maxTimestamp' : tmax,
			   'ra' : ra,
			   'dec' : dec,
			   'radius' : radius}
	astro_query(options, store='store', verbose=verbose)


##########################################################################################

def astro_getFT2(tmin, tmax, outfile='FT2.fits', verbose=True):
	options = {'event-sample' : 'P7_P202_ALL',
			   'output-ft2-30s' : outfile,
			   'minTimestamp' : tmin,
			   'maxTimestamp' : tmax}
	astro_query(options, store='storeft2', verbose=verbose)


##########################################################################################

def dataCatalogQuery_Old(options, MET=None, tmin=None, tmax=None, verbose=True, dataLocation='/Data/Flight/Level1/LPA'):

	import FTmerge

	if MET is None:
		METStart = float(options['minTimestamp'])
		METStop = float(options['maxTimestamp'])
		MET = METStart
		tmin = 0
		tmax = METStop - METStart
	else:
		METStart = MET + tmin
		METStop = MET + tmax

	# Determine which type of file is to be retrieved
	if 'output-ft2-1s' in options.keys():
		group = 'FT2SECONDS'
		mergedFile = options['output-ft2-1s']							
	elif 'output-ft2-30s' in options.keys():
		group = 'FT2'
		mergedFile = options['output-ft2-30s']					
	elif 'output-ft1' in options.keys():
		group = 'EXTENDEDFT1'
		mergedFile = options['output-ft1']
	else:
		print 'Unrecognized data type. Valid data types include:\n output-ft2-1s\n output-ft2-30s\n output-ft1'
		return

	# Path the datacat command
	command = datacat_executable

	# Add the data type 
	command = command + ' ' + 'find --group %s' % group

	# Add the MET filter
	command = command + ' ' + "--filter 'nMetStop>=%s && nMetStart<%s'" % (METStart, METStop)

	# Add the data location
	command = command + ' ' + dataLocation

	# Issue the command and read the lines
	print "\nIssuing command:"
	print command
	process = subprocess.Popen(command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, close_fds=True)
	dataCatalogFiles = process.stdout.readlines()

	if len(dataCatalogFiles) == 0:
		# print "\nNo available data.\n"
		return None

	if any('Error' in line for line in dataCatalogFiles):
		# print "\nNo available data.\n"
		return None

	# Sort the filenames
	dataCatalogFiles.sort()

	if verbose == True:
		print "\nAvailable files:"
		for dataCatalogFile in dataCatalogFiles:
			print dataCatalogFile.strip()

	# Extract the location to store the temporary files
	directory = '/'.join(mergedFile.split('/')[0:-1])

	# Loop through each file and download them
	print "\nRetrieving files..."
	for dataCatalogFile in dataCatalogFiles:
		command = xrdcp_executable + ' %s %s' % (dataCatalogFile.strip(), directory)
		print command.strip('\n')
		# process = subprocess.Popen(command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, close_fds=True)
		os.system(command)

	# Create the list of files to be merged
	mergeList = directory + '/MergeList.txt'
	output = open(mergeList, 'w')

	dataCatalogFiles_local = []
	for dataCatalogFile in dataCatalogFiles:
		localFile = directory + '/' + dataCatalogFile.split('/')[-1]
		dataCatalogFiles_local.append(localFile.strip())
		output.write("%s" % localFile)

	output.close()

	if 'EXTENDEDFT1' in group:
		print ""
		# print "\nFTmerge.ft1merge(dataCatalogFiles_local, %s)" % mergedFile
		FTmerge.ft1merge(dataCatalogFiles_local, mergedFile)

	else:
		print ""
		# print "\nFTmerge.ft2merge(dataCatalogFiles_local, %s)" % mergedFile
		FTmerge.ft2merge(dataCatalogFiles_local, mergedFile)

	# Remove intermediate files
	for dataCatalogFile_local in dataCatalogFiles_local:
		os.remove(dataCatalogFile_local)

	return mergedFile

##########################################################################################

def dataCatalogQuery(options, MET=None, tmin=None, tmax=None, verbose=True, clobber=True):

	import FTmerge

	# Define the data locations
	dataLocation_current = '/Data/Flight/Level1/LPA'
	dataLocation_reprocess = '/Data/Flight/Reprocess/P305'
	dataLocation_FT2 = '/Data/Flight/Level1/LPA'

	if MET is None:
		METStart = float(options['minTimestamp'])
		METStop = float(options['maxTimestamp'])
		MET = METStart
		tmin = 0
		tmax = METStop - METStart
	else:
		METStart = MET + tmin
		METStop = MET + tmax

	# Determine which type of file is to be retrieved
	if 'output-ft2-1s' in options.keys():
		group = 'FT2SECONDS'
		mergedFile = options['output-ft2-1s']							
	elif 'output-ft2-30s' in options.keys():
		group = 'FT2'
		mergedFile = options['output-ft2-30s']					
	elif 'output-ft1' in options.keys():
		group = 'FT1'
		mergedFile = options['output-ft1']
	else:
		print 'Unrecognized data type. Valid data types include:\n output-ft2-1s\n output-ft2-30s\n output-ft1'
		return False

	if 'P8_P302_BASE' in options['event-sample']:

		###########################
		# Get the legacy FT1 data #
		###########################

		# Add the data type 
		command = datacat_executable + ' ' + 'find --group %s' % group

		# Add the MET filter
		command = command + ' ' + "--filter 'nMetStop>=%s && nMetStart<%s'" % (METStart, METStop)

		# Add the data location
		command = command + ' ' + '/Data/Flight/Level1/LPA'

		# Issue the command and read the lines
		print "\nIssuing command:"
		print command
		process = subprocess.Popen(command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, close_fds=True)

		# Capture the output
		dataCatalogOutput = process.stdout.readlines()

		# Extract the filenames from the output
		dataCatalogFiles = []
		for dataCatalogLine in dataCatalogOutput:
			if 'root://' in dataCatalogLine:
				dataCatalogFiles.append(dataCatalogLine)

		dataCatalogOutput_filenames = []
		for line in dataCatalogFiles:
			filename = line.split('/')[-1].strip('\n')
			dataCatalogOutput_filenames.append(filename)

		index_sort = numpy.argsort(dataCatalogOutput_filenames)

		# Sort the filenames
		dataCatalogFiles = numpy.array(dataCatalogFiles)
		dataCatalogFiles = dataCatalogFiles[index_sort]
		dataCatalogFiles = list(dataCatalogFiles)

		# # Sort the filenames
		# dataCatalogFiles.sort()


	elif 'FT1' in group:

		################################
		# Get the reprocessed FT1 data #
		################################

		# Add the data type 
		command = datacat_executable + ' ' + 'find --group %s' % group

		# Add the MET filter
		command = command + ' ' + "--filter 'nMetStop>=%s && nMetStart<%s'" % (METStart, METStop)

		# Add the data location
		command = command + ' ' + dataLocation_reprocess

		# Issue the command and read the lines
		print "\nIssuing command:"
		print command
		process = subprocess.Popen(command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, close_fds=True)

		# Capture the output
		dataCatalogOutput_reprocess = process.stdout.readlines()

		# Extract the filenames from the output
		dataCatalogFiles_reprocess = []
		for dataCatalogLine in dataCatalogOutput_reprocess:
			if 'root://' in dataCatalogLine:
				dataCatalogFiles_reprocess.append(dataCatalogLine)


		# Sort the filenames
		dataCatalogOutput_filenames = []
		for line in dataCatalogFiles_reprocess:
			filename = line.split('/')[-1].strip('\n')
			dataCatalogOutput_filenames.append(filename)

		index_sort = numpy.argsort(dataCatalogOutput_filenames)
		dataCatalogFiles_reprocess = numpy.array(dataCatalogFiles_reprocess)
		dataCatalogFiles_reprocess = dataCatalogFiles_reprocess[index_sort]
		dataCatalogFiles_reprocess = list(dataCatalogFiles_reprocess)


		# # Sort the filenames
		# dataCatalogFiles_reprocess.sort()

		############################
		# Get the current FT1 data #
		############################

		# Add the data type 
		command = datacat_executable + ' ' + 'find --group %s' % group

		# Add the MET filter
		# command = command + ' ' + "--filter 'nMetStart>564939451 && nMetStop>=%s && nMetStart<%s'" % (METStart, METStop)
		command = command + ' ' + "--filter 'nMetStart>564945418 && nMetStop>=%s && nMetStart<%s'" % (METStart, METStop)

		# Add the data location
		command = command + ' ' + dataLocation_current

		# Issue the command and read the lines
		print "\nIssuing command:"
		print command
		process = subprocess.Popen(command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, close_fds=True)

		# Capture the output
		dataCatalogOutput_current = process.stdout.readlines()

		# Extract the filenames from the output
		dataCatalogFiles_current  = []
		for dataCatalogLine in dataCatalogOutput_current:
			if 'root://' in dataCatalogLine:
				dataCatalogFiles_current .append(dataCatalogLine)

		# Sort the filenames
		dataCatalogOutput_filenames = []
		for line in dataCatalogFiles_current:
			filename = line.split('/')[-1].strip('\n')
			dataCatalogOutput_filenames.append(filename)

		index_sort = numpy.argsort(dataCatalogOutput_filenames)
		dataCatalogFiles_current = numpy.array(dataCatalogFiles_current)
		dataCatalogFiles_current = dataCatalogFiles_current[index_sort]
		dataCatalogFiles_current = list(dataCatalogFiles_current)

		# Combine the list of available files
		dataCatalogFiles = dataCatalogFiles_reprocess + dataCatalogFiles_current


	elif 'FT2' in group:

		####################
		# Get the FT2 data #
		####################

		# Add the data type 
		command = datacat_executable + ' ' + 'find --group %s' % group

		# Add the MET filter
		command = command + ' ' + "--filter 'nMetStop>=%s && nMetStart<%s'" % (METStart, METStop)

		# Add the data location
		command = command + ' ' + dataLocation_FT2

		# Issue the command and read the lines
		print "\nIssuing command:"
		print command
		process = subprocess.Popen(command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, close_fds=True)

		# Capture the output
		dataCatalogOutput = process.stdout.readlines()

		# Extract the filenames from the output
		dataCatalogFiles = []
		for dataCatalogLine in dataCatalogOutput:
			if 'root://' in dataCatalogLine:
				dataCatalogFiles.append(dataCatalogLine)
			
		dataCatalogOutput_filenames = []
		for line in dataCatalogFiles:
			filename = line.split('/')[-1].strip('\n')
			dataCatalogOutput_filenames.append(filename)

		index_sort = numpy.argsort(dataCatalogOutput_filenames)

		# Sort the filenames
		dataCatalogFiles = numpy.array(dataCatalogFiles)
		dataCatalogFiles = dataCatalogFiles[index_sort]
		dataCatalogFiles = list(dataCatalogFiles)


	# Check to see if any files are available
	if len(dataCatalogFiles) == 0:
		print "\nNo available data\n"
		return False

	if any('Error' in line for line in dataCatalogFiles):
		print "\nNo available data\n"
		return False

	if verbose == True:
		print "\nAvailable files:"
		for dataCatalogFile in dataCatalogFiles:
			print dataCatalogFile.strip()


	# Extract the location to store the temporary files
	directory = '/'.join(mergedFile.split('/')[0:-1])

	# print "\nCurrent working directory:\n%s" % os.getcwd()

	# Loop through each file and download them
	print "\nRetrieving %s files..." % len(dataCatalogFiles)
	for dataCatalogFile in dataCatalogFiles:
		command = xrdcp_executable + ' -s %s %s' % (dataCatalogFile.strip(), directory.strip())
		if verbose == True:
			print command.strip('\n')
		# process = subprocess.Popen(command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, close_fds=True)
		os.system(command)
	print "Done."

	# Create the list of files to be merged
	print ""
	mergeList = directory + '/MergeList.txt'
	output = open(mergeList, 'w')

	dataCatalogFiles_local = []
	for dataCatalogFile in dataCatalogFiles:
		localFile = directory + '/' + dataCatalogFile.split('/')[-1]

		dataCatalogFiles_local.append(localFile.strip())
		output.write("%s" % localFile)

	output.close()

	if os.path.isfile(mergedFile) == True and clobber == True:
		print "\nDeleting existing file:\n%s\n" % mergedFile
		os.remove(mergedFile)

	if 'FT1' in group:
		print "\nMerging files..."
		print ""
		# print "\nFTmerge.ft1merge(dataCatalogFiles_local, %s)" % mergedFile
		FTmerge.ft1merge(dataCatalogFiles_local, mergedFile, verbose=verbose)

	else:
		print "\nMerging files..."
		# print "\nFTmerge.ft2merge(dataCatalogFiles_local, %s)" % mergedFile
		FTmerge.ft2merge(dataCatalogFiles_local, mergedFile, verbose=verbose)

	# Remove intermediate files
	for dataCatalogFile_local in dataCatalogFiles_local:
		os.remove(dataCatalogFile_local)

	print "\nMerged file saved to:\n%s\n" % mergedFile


	return True

##########################################################################################

def make_ds9_reg(ra, dec, outfile='CandidateSource.reg'):
	tpl = """# Region file format: DS9 version 4.0
# Filename: cmap_sum.fits
global color=green font="helvetica 10 normal" select=1 highlite=1 edit=1 move=1 delete=1 include=1 fixed=0 source
fk5
point(%.3f,%.3f) # point=circle
"""
	output = open(outfile, 'w')
	output.write(tpl % (ra, dec))
	output.close()


##########################################################################################

def writeXML(self, ra, dec, galpropModel, isotropicModel, outfile='SourceModel.xml'):
	output = open(outfile, 'w')
	output.write(Source_xml % (ra, dec, galpropModel, isotropicModel))
	output.close()


##########################################################################################

def addCandidateSource(ra, dec, xmlModel, fixIndex=False):

	print "\nAdding a candidate source at RA=%s Dec=%s to the xml model..." % (ra, dec) 

	if fixIndex == True:
		print "Spectral index set fixed."
		freeFlag = "0"
	else:
		print "Spectral index set free."		
		freeFlag = "1"

	# GRBAnalysis
	# 	CandidateSource = """
	# <source name="CandidateSource" type="PointSource">
	# 	<spectrum type="PowerLaw2">
	# 	  <parameter free="1" max="1000000" min="1e-10" name="Integral" scale="1e-06" value="0.01" />
	# 	  <parameter free="1" max="0.01" min="-6" name="Index" scale="1" value="-2.2" />
	# 	  <parameter free="0" max="200000.0" min="20.0" name="LowerLimit" scale="1.0" value="100.0"/>
	# 	  <parameter free="0" max="300000.0" min="20.0" name="UpperLimit" scale="1.0" value="1e5"/>
	# 	</spectrum>
	# 	<spatialModel type="SkyDirFunction">
	# 	  <parameter free="0" max="360." min="-360." name="RA" scale="1.0" value="%.3f"/>
	# 	  <parameter free="0" max="90." min="-90." name="DEC" scale="1.0" value="%.3f"/>
	# 	</spatialModel>
	#   </source>
	# </source_library>
	# """ % (float(ra), float(dec))

	# 	# pyapp.py
	# 	CandidateSource = """
	# <source name="CandidateSource" type="PointSource">
	# 	<spectrum type="PowerLaw2">
	# 	  <parameter free="1" max="1000" min="1e-06" name="Integral" scale="1e-08" value="1" />
	# 	  <parameter free="1" max="0.01" min="-6" name="Index" scale="1" value="-2.2" />
	# 	  <parameter free="0" max="200000.0" min="20.0" name="LowerLimit" scale="1.0" value="100.0"/>
	# 	  <parameter free="0" max="300000.0" min="20.0" name="UpperLimit" scale="1.0" value="1e5"/>
	# 	</spectrum>
	# 	<spatialModel type="SkyDirFunction">
	# 	  <parameter free="0" max="360." min="-360." name="RA" scale="1.0" value="%.3f"/>
	# 	  <parameter free="0" max="90." min="-90." name="DEC" scale="1.0" value="%.3f"/>
	# 	</spatialModel>
	#   </source>
	# </source_library>
	# """ % (float(ra), float(dec))

	# Custom with frozen spectral index
	CandidateSource = """
<source name="CandidateSource" type="PointSource">
	<spectrum type="PowerLaw2">
	  <parameter free="1" max="1e10" min="1e-20" name="Integral" scale="1e-08" value="1" />
	  <parameter free="%s" max="0.01" min="-6" name="Index" scale="1" value="-2.1" />
	  <parameter free="0" max="200000.0" min="20.0" name="LowerLimit" scale="1.0" value="100.0"/>
	  <parameter free="0" max="300000.0" min="20.0" name="UpperLimit" scale="1.0" value="1e5"/>
	</spectrum>
	<spatialModel type="SkyDirFunction">
	  <parameter free="0" max="360." min="-360." name="RA" scale="1.0" value="%.3f"/>
	  <parameter free="0" max="90." min="-90." name="DEC" scale="1.0" value="%.3f"/>
	</spatialModel>
  </source>
</source_library>
""" % (freeFlag, float(ra), float(dec))


	xmlModelContents = open(xmlModel).read()
	xmlModelContents = xmlModelContents.replace('</source_library>',CandidateSource)
	xmlModelContentsAppended = open(xmlModel,'w')
	xmlModelContentsAppended.write(xmlModelContents)
	xmlModelContentsAppended.close()
	# print 'Done.'



##########################################################################################

def removeCandidateSource(xmlModel, xmlModelModified, candidateSource='CandidateSource', RemoveSource=True, FixSources=False):

	# Open the files
	infile = open(xmlModel,'r')
	outfile = open(xmlModelModified,'w')

	# Read in the lines from the original flare file
	lines = infile.readlines()

	# Loop through each line 
	doFix = True
	eraseLine = False

	for line in lines:

		newline = line

		# Fix all non-diffuse model components
		if 'type="DiffuseSource">' in newline:
			print 'Keeping Component:'
			print newline.rstrip()
			doFix = False

		# Make sure the CandidateSource is not affected
		if 'name="%s"' % candidateSource in newline:
			print 'Keeping Component:'
			print newline.rstrip()
			doFix = False

		if '<source name=' in line:
			SourceName = line

		if 'free="1"' in line and doFix == True and FixSources == True:
			print 'Fixing Component:'
			print SourceName.rstrip()
			newline = line.replace('free="1"','free="0"')

		if '</source>' in line and doFix == False:
			doFix = True

		# Remove the candidate source from the model    
		if candidateSource in line and RemoveSource == True:
			print 'Removing Component:'
			print candidateSource
			newline = ''
			eraseLine = True

		if '</source>' in line and eraseLine == True:
			newline = ''
			eraseLine = False

		if eraseLine == True:
			newline = ''

		# Save the modified line
		outfile.write(newline)

	print "\n\nWriting modified xml file to: %s" % xmlModelModified
	infile.close()
	outfile.close()
	print "Done."


##########################################################################################

def modifySourceModel(xmlModel, xmlModelModified, candidateSource='CandidateSource', RemoveSource=True, FixSources=True):

	# Open the files
	infile = open(xmlModel,'r')
	outfile = open(xmlModelModified,'w')

	# Read in the lines from the original flare file
	lines = infile.readlines()

	# Loop through each line 
	doFix = True
	eraseLine = False

	for line in lines:

		newline = line

		# Fix all non-diffuse model components
		if 'type="DiffuseSource">' in newline:
			print 'Keeping Component:'
			print newline.rstrip()
			doFix = False

		# Make sure the CandidateSource is not affected
		if 'name="%s"' % candidateSource in newline:
			print 'Keeping Component:'
			print newline.rstrip()
			doFix = False

		if '<source name=' in line:
			SourceName = line

		if 'free="1"' in line and doFix == True and FixSources == True:
			print 'Fixing Component:'
			print SourceName.rstrip()
			newline = line.replace('free="1"','free="0"')

		if '</source>' in line and doFix == False:
			doFix = True

		# Remove the candidate source from the model    
		if candidateSource in line and RemoveSource == True:
			print 'Removing Component:'
			print candidateSource
			newline = ''
			eraseLine = True

		if '</source>' in line and eraseLine == True:
			newline = ''
			eraseLine = False

		if eraseLine == True:
			newline = ''

		# Save the modified line
		outfile.write(newline)

	print "Writing modified xml file to:\n%s" % xmlModelModified
	infile.close()
	outfile.close()
	print "\nDone.\n"


##########################################################################################

def extractSources(xmlModel, sourceNames):

	# Open the files
	infile = open(xmlModel,'r')
	outfile = open(sourceNames,'w')

	# Read in the lines from the original flare file
	lines = infile.readlines()

	# Go through each line and extract the source names
	SourceNames =[]
	Values = []
	for line in lines:
		if '<source name=' in line:

			# Extract the source name
			SourceName = line
			SourceName = SourceName.replace('  <source name="','')
			SourceName = SourceName[0:SourceName.find('"')]
			SourceName = SourceName.replace('_2FGL', '2FGL_')

			# Extract the url value to the passed
			Value = SourceName
			Value = SourceName.replace('+','%2B')

			# Add the source names and values to their respective arrays
			SourceNames.append(SourceName)
			Values.append(Value)



	# Remove the candidate source, and the galactic, and isotropic components
	SourceNames = SourceNames[1:-2]

	# Add a none source
	SourceNames.insert(0,'none')

	# Write the source names to a file
	for Value, Source in zip(Values, SourceNames):
		line = '<option value="' + Value + '">' + Source + '</option>\n'
		outfile.write(line)

	print "Writing source names file to:\n%s" % sourceNames
	infile.close()
	outfile.close()
	print "Done."


##########################################################################################

def setPfilesDirectory(pfile_dir, verbose=False):
	"""each thread/job which uses FTOOLS must have its own
	PFILES dir"""
	
	try:
		hea_pdir 		= os.getenv("HEADAS")+"/syspfiles/"
		gt_pdir  		= os.getenv("INST_DIR")+"/syspfiles/"
		# gtgrb_pdir 		= os.getenv("INST_DIR")+"/GtGRB/pfiles/"
	except:
		print '\n*** Science tools have not be inialized! ***\n'
		print 'Exiting!'
		return
	

	if(os.path.isdir(pfile_dir)==False):
		print "\nCreating custom pfile directory:\n%s" % pfile_dir        
		cmd = "mkdir -p "+pfile_dir
		os.system(cmd)

	# --- now copy all the .par files
	cmd = "cp %s/*.par %s"%(hea_pdir,pfile_dir)
	os.system(cmd)
	
	cmd = "cp %s/*.par %s"%(gt_pdir,pfile_dir)
	os.system(cmd)

	# ---Set the new environmental PFILES    
	#os.putenv("PFILES",pfile_dir)
	os.environ['PFILES'] = pfile_dir

	if verbose is True:
		print "\nSetting PFILES directory:"
		print pfile_dir

	# --- test


	return pfile_dir


##########################################################################################	

def customRALabel(deg):
	if (deg == 360):
		return ''
	return r'%s$^{\circ}$' % deg


##########################################################################################

def customDecLabel(deg):
	return r'%s$^{\circ}$' % deg


##########################################################################################	

def make_colormap(seq):
	"""Return a LinearSegmentedColormap
	seq: a sequence of floats and RGB-tuples. The floats should be increasing
	and in the interval (0,1).
	"""
	seq = [(None,) * 3, 0.0] + list(seq) + [1.0, (None,) * 3]
	cdict = {'red': [], 'green': [], 'blue': []}
	for i, item in enumerate(seq):
		if isinstance(item, float):
			r1, g1, b1 = seq[i - 1]
			r2, g2, b2 = seq[i + 1]
			cdict['red'].append([item, r1, r2])
			cdict['green'].append([item, g1, g2])
			cdict['blue'].append([item, b1, b2])
	return mcolors.LinearSegmentedColormap('CustomMap', cdict)


##########################################################################################

# def MakeButterflyPlot(sourceName):
# 	E1 = like2.model[sourceName].funcs['Spectrum'].getParam('LowerLimit').value()
#     E2 = like2.model[sourceName].funcs['Spectrum'].getParam('UpperLimit').value()
# 	gamma = like2.model[sourceName].funcs['Spectrum'].getParam('Index').value()
# 	I = like2.model[sourceName].funcs['Spectrum'].getParam('Integral').value()
# 	cov_gg = like2.covariance[16][16]
# 	cov_II = like2.covariance[15][15]
# 	cov_Ig = like2.covariance[15][16]
# 	print "Index: " + str(gamma) + " +/- " + str(math.sqrt(cov_gg))
# 	print "Integral: " + str(I) + " +/- " + str(math.sqrt(cov_II))
# 	print E1,E2
# 	epsilon = (E2/E1)**(1-gamma)
# 	logE0 = (math.log(E1) - epsilon*math.log(E2))/(1-epsilon) + 1/(gamma-1) + cov_Ig/(I*cov_gg)
# 	E0 = math.exp(logE0)
# 	print E0


	
##########################################################################################

def forceAspect(ax,aspect=1):
	im = ax.get_images()
	extent =  im[0].get_extent()
	ax.set_aspect(abs((extent[1]-extent[0])/(extent[3]-extent[2]))/aspect)


##########################################################################################

def removeSources(DuplicateSources, Names_SourcesUnique, RA_SourcesUnique, DEC_SourcesUnique):

	for Source in DuplicateSources:
		i = numpy.where(Names_SourcesUnique == Source)
		Names_SourcesUnique = numpy.delete(Names_SourcesUnique,i)
		RA_SourcesUnique = numpy.delete(RA_SourcesUnique,i)
		DEC_SourcesUnique = numpy.delete(DEC_SourcesUnique,i)
		pass

	return Names_SourcesUnique, RA_SourcesUnique, DEC_SourcesUnique


##########################################################################################

def extractCoordinates(xmlModel, Source):

	# Define some default values
	sourceFound = False
	sourceRA = None
	sourceDEC = None

	# Loop through the xml file and look for the requested source 
	for line in fileinput.input([xmlModel]):
		if Source in line:
			sourceFound = True

		# Extract the RA and Dec for extended sources
		if ('spatialModel file=' in line) and (sourceFound == True):
			lowerIndex = line.find('"')+1
			upperIndex = lowerIndex + line[lowerIndex:].find('"')
			SpatialModel = line[lowerIndex:upperIndex]

			# Open the spatial model and extract the coordinates
			fitsfile = astro_fits.open(SpatialModel)
			header = fitsfile[0].header
			sourceRA = float(header['CRVAL1'])
			sourceDEC = float(header['CRVAL2'])

		# Extract the RA for a point source
		if ('name="RA"' in line) and (sourceFound == True):
			sourceRA = line[line.find('value='):]
			sourceRA = sourceRA.replace('/>','')
			sourceRA = sourceRA.replace('value=','')
			sourceRA = sourceRA.replace('"','')
			sourceRA = float(sourceRA)

		# Extract the Dec for a point source		
		if ('name="DEC"' in line) and (sourceFound == True):
			sourceDEC = line[line.find('value='):]
			sourceDEC = sourceDEC.replace('/>','')			
			sourceDEC = sourceDEC.replace('value=','')
			sourceDEC = sourceDEC.replace('"','')
			sourceDEC = float(sourceDEC)

		# Stop recording values
		if ('</source>' in line):
			sourceFound = False

	fileinput.close()

	return sourceRA, sourceDEC


##########################################################################################

def plotImage(image, wcs_astropy, filename=None, colorbarLabel=None, colorbarScientificNotation=False, ROI=None, stretchColorValue=None, maxValue=100, eps=False):

	# Convert the astropy wcs objec to a pywcs wcs object
	header_astropy = wcs_astropy.to_header()

	header_pyfits = astro_fits.Header()

	for key in header_astropy.keys():
		header_pyfits[key] = header_astropy[key]

	# Create a hdu object
	hdu = astro_fits.PrimaryHDU(header=header_pyfits)

	# Create a new wcs object from the hdu
	wcs = pywcs.WCS(hdu.header)

	# Add the dimensions to the wcs object
	xsize = int(image.shape[0])-1
	ysize = int(image.shape[1])-1
	wcs.naxis1 = xsize
	wcs.naxis2 = ysize

	# Create a new plot figure
	fig = plot.figure(figsize=(8.5, 8.28) )

	# Create an image using the wcs object
	fig_wcs = aplpy.FITSFigure(wcs, figure=fig)

	if stretchColorValue != None:
		image[0][0] = stretchColorValue

	if maxValue != None:
		i = numpy.where(image >= maxValue)
		image[i] = maxValue

	# Plot the data
	# plot.imshow(image, interpolation='nearest')
	plot.imshow(image, interpolation='none')

	# Add a colorbar
	if colorbarScientificNotation == True:
		cbar = plot.colorbar(pad=0.01, aspect=25, shrink=0.84, format='%.1e')
	else:
		cbar = plot.colorbar(pad=0.01, aspect=25, shrink=0.84)

	# Add a label to the colorbar
	if colorbarLabel != None:
		cbar.set_label(colorbarLabel)

	# Add grid lines and labels
	fig_wcs.add_grid()
	fig_wcs.axis_labels.set_font(size='large', weight='medium', stretch='normal', family='sans-serif', style='normal', variant='normal')

	# Tick labels:
	fig_wcs.tick_labels.show()
	fig_wcs.tick_labels.show_x()
	fig_wcs.tick_labels.show_y()

	try:
		fig_wcs.tick_labels.set_xformat('ddd:dd')
		fig_wcs.tick_labels.set_yformat('ddd:dd')
	except:
		fig_wcs.tick_labels.set_xformat('%0.2f')
		fig_wcs.tick_labels.set_yformat('%0.2f')


	# Overlay a region file, if available
	if os.path.isfile(regionFile) == True:

		# Calculate the corner coordinates
		ra_max = wcs_astropy.all_pix2world(0,0,0)[0]
		dec_min = wcs_astropy.all_pix2world(0,0,0)[1]
		ra_min = wcs_astropy.all_pix2world(xsize-1,ysize-1,0)[0]
		dec_max = wcs_astropy.all_pix2world(xsize-1,ysize-1,0)[1]

		print "\nSuperimposing ds9 region..."
		with open(regionFile, 'r') as file:
			for line in file:
				line=line.strip()
				if 'point' not in line:
					continue
				if ";" in line:
						coord=line.split("#")[0].split(";")[0]
						ra, dec=line.split("#")[0].split(";")[1].replace("point(", "").replace(")", "").split(",")
						# name=line.split("{")[-1].replace(" ", "").replace("}", "")
						name=line.split("{")[-1].replace("}", "")
						if coord!="J2000":
							print "pyapp.fitstopng: region support is experimental, only J2000 ra-dec is implemented."
							fig.save(outfile)
							return
				else:
					ra, dec=line.split("#")[0].replace("point(", "").replace(")", "").split(",")
					# name=line.split("{")[-1].replace(" ", "").replace("}", "")
					name=line.split("{")[-1].replace("}", "")					
					xmin, xmax, ymin, ymax=0., 360., -90., 90.      #temporary hack for different format of region files

				# Make sure the coordinates are floats
				ra = float(ra)
				dec = float(dec)

				# Only plot sources that are within the image area
				if ra > ra_min and ra < ra_max and dec > dec_min and dec < dec_max:
					print "adding source", name, " at (ra=%f, dec=%f) deg" % (ra, dec) 
					fig_wcs.show_markers(ra, dec, edgecolor='lightgray', facecolor='lightgray', marker='x', alpha=0.6, s=40, linewidths=1.5, clip_on=True)
					fig_wcs.add_label(ra, dec-0.35, name, color='lightgray', clip_on=True, alpha=0.6)

	if ROI != None:

		ra_center = wcs_astropy.to_header()['CRVAL1']
		dec_center = wcs_astropy.to_header()['CRVAL2']
		# x_center = wcs_astropy.wcs_world2pix(ra_center,dec_center,0)[0].item()
		# y_center = wcs_astropy.wcs_world2pix(ra_center,dec_center,0)[1].item()

		if type(ROI) is list:
			for roi in ROI:
				fig_wcs.show_circles(ra_center, dec_center, roi, linestyle='dashed', edgecolor='lightgray', facecolor='none')
		else:
			fig_wcs.show_circles(ra_center, dec_center, ROI, linestyle='dashed', edgecolor='lightgray', facecolor='none')


	# Transform the image variable name to a filename
	if filename == None:
		for key, value in list(locals().iteritems()):
			if value is image:

				if eps == False:
					filename = key + '.png'
				else:
					filename = key + '.eps'


	# Save the figure
	print '\nSaving image to: %s\n' % filename
	fig_wcs.save(filename)


##########################################################################################

def sourceAnalysis(sourceName, ra, dec, tmin, tmax, emin=100, emax=1e5, tsMin=25, irfs='P8R3_SOURCE_V2', ROI=12, zmax=90, association='none', dra=7, ddec=7, tsmapBinSize=0.15, getData=True,\
 getFT1=True, getFT2=True, generateFiles=True, performLikelihoodFit=True, makeSourceMap=False, maketsmap=False, makeSummaryMap=False, makeModelMap=False, cleanup=True, cleanupAll=False, \
 nuke=False, justGetData=False, fixedModel=True, statistic='UNBINNED', optimizer='MINUIT', optimizerSecondPass='NEWMINUIT', skipDiffuseResponse=False, performRefinedFit=False, makeModel=True, \
 plotFit=False, makeAllSkyExposureMap=False, xref_allSky=None, yref_allSky=None, maxRandomWait=120, removeWeakSources=False, removeCatalogSources=False, freezeGalacticComponent=False, \
 makePhotonProbs=False, makePhotonMap=False, useDataCatalog=True, useAstroServer=False, useBayesianUL=True, useProfileLikelihoodUL=False, tsCutoff=2, makeSpectralFiles=False, freeVariableSources=False, \
 use4FGL=True, repositoryJob=False, performPrefit=False, resetUnboundIndexValues=True, makeCountsMap=True, performFreeIndexFit=True, tsMin_fluxExtraction=1, tsMin_upperLimits=4, verbose=True, \
 excludeGRBs=True, excludeSolarFlares=True):

	# Import additional libraries
	import traceback
	import astropy.io.fits as pyfits
	import time
	import numpy

	# Make sure the required arguments are floats
	ra = float(ra)
	dec = float(dec)
	tmin = int(float(tmin))
	tmax = int(float(tmax))
	emin = float(emin)
	emax = float(emax)
	tsMin = float(tsMin)

	print "\nPerforming analysis on: %s" % sourceName
	print "RA = %s, Dec = %s" % (ra, dec)	
	print "tmin = %s, tmax = %s" % (tmin, tmax)
	print "emin = %s, emax = %s" % (emin, emax)
	print "irfs = %s" % irfs
	print "ROI = %s" % ROI
	print "zmax = %s" % zmax
 
	print "\nFitting strategies:"
	print "Fix sources to their catalog values = %s" % fixedModel
	print "Leave variable source normalizations free = %s" % freeVariableSources
	print "Perform pre-fit where ALL sources are frozen to catalog values = %s" % performPrefit
	print "Perform secondary fit with a free spectral index = %s" % performFreeIndexFit
	print "Remove all catalog sources = %s" % removeCatalogSources
	print "Remove weak (TS < %s) catalog sources = %s" % (tsCutoff, removeWeakSources)
	print "Freeze Galactic component = %s" % freezeGalacticComponent

	print "\nLikelihood fit parameters:"
	print "Statistic: %s" % statistic
	print "Optimizer: %s" % optimizer

	if use4FGL == True:
		print "\nCatalog: %s" % '4FGL'
	else:
		print "\nCatalog: %s" % '3FGL'

	print "\nRepository job = %s" % repositoryJob

	print "\nLAT data source:"
	if useDataCatalog == True:
		print "Data catalog"
	elif useAstroServer == True:
		print "Astro server"
	else:
		print "Astro server"

	if maketsmap == True:
		print '\nTS map parameters:'
		print "dRA = %s, dDec = %s, binsize=%s" % (dra, ddec, tsmapBinSize)

	# Check if the user has write access to this location.  If not, create a subdirectory in the currnet working directory
	if os.access(ResultsDirectory, os.W_OK) == False:

		# Set the output directory to the working directory
		OutputDirectory = os.getcwd() + '/%s' % sourceName
	else:

		# Set the output directory within the likelihood directory 
		OutputDirectory = "%s/%s" % (ResultsDirectory, sourceName)

	# Check if this is a repository job and if so, override the output directory
	if repositoryJob == True:
		sourceName_withUnderscore = sourceName.split('_')[0] + '_' + sourceName.split('_')[1]
		cadence = sourceName.split('_')[2]
		binID_withPrefix = sourceName.split('_')[3]
		OutputDirectory = "%s/Results/%s/%s/%s" % (RepositoryDirectory, sourceName_withUnderscore, cadence, binID_withPrefix)


	# Get the job id, if it exists
	job_id = os.environ.get('SLURM_JOB_ID')

	# # Wait a period of time before starting in order to not crash the asf/nsf disks at SLAC, but only if this is a batch job
	if job_id != None:

	# 	try:
	# 		if 'Source' in sourceName:
	# 			sourceNumber = int(sourceName.replace('Source'))
	# 			waitTime = sourceNumber * 20
	# 		elif 'bin' in sourceName:
	# 			bin_id = sourceName.split('_')[3].replace('bin','')
	# 			waitTime = float(bin_id)/10.0
	# 		else:
	# 			waitTime = random.random() * maxRandomWait

	# 	except Exception, message:
	# 		print message
	# 		print traceback.format_exc()
	# 		waitTime = random.random() * maxRandomWait

	# 	print "\nWaiting %s seconds before starting..." % waitTime
	# 	time.sleep(waitTime)
	# 	print "Proceeding."

		# Defind the temporary scratch directories
		Username = getpass.getuser()
		# ScratchDirectoryJobSpecific = "/sdf/scratch" + "/%s/%s" % (Username, job_id)
		ScratchDirectoryJobSpecific = "/lscratch" + "/%s/%s" % (Username, job_id)
		ScratchDirectory = ScratchDirectoryJobSpecific

		# Save the name of the original output directory
		OutputDirectory_NonScratch = OutputDirectory

		# Set the scratch directory to be the output directory
		OutputDirectory = ScratchDirectory


	# Register the job with the database
	if repositoryJob == True:
		print "\nUpdating database..."
		source_name = sourceName.split('_')[0] + ' ' + sourceName.split('_')[1]
		bin_id = sourceName.split('_')[3].replace('bin','')
		DatabaseTools.registerJobStart(source_name, cadence, bin_id, job_id, verbose=True)
		print "Done."


	# Create the output directory
	print "\nCreating custom output directory:\n%s" % OutputDirectory        
	cmd = "mkdir -p " + OutputDirectory
	os.system(cmd)


	# Extended source templates
	#extendedSourcesDirectory = LikelihoodDirectory + '/ExtendedSources/Extended_archive_v18/Templates'
	extendedSourcesDirectory = LikelihoodDirectory + '/ExtendedSources/Extended_8years/Templates'

	# Catalog files
	Catalog2FGL = LikelihoodDirectory + '/Catalogs/gll_psc_v08.fit'
	Catalog3FGL = LikelihoodDirectory + '/Catalogs/gll_psc_v16.fit'
	# Catalog4FGL = LikelihoodDirectory + '/Catalogs/gll_psc_v20.fit'		# DR1
	Catalog4FGL = LikelihoodDirectory + '/Catalogs/gll_psc_v27.fit'		# DR2

	# Diffuse and isotropic models
	galpropModel = LikelihoodDirectory + '/DiffuseModels/gll_iem_v06.fits'

	# Select the appropriate isotropic model
	if 'P8R3_SOURCE_V2' in irfs:
		isotropicModel = LikelihoodDirectory + '/DiffuseModels/iso_P8R3_SOURCE_V2.txt'
	elif 'P8R3_TRANSIENT020_V2' in irfs:
		isotropicModel = LikelihoodDirectory + '/DiffuseModels/iso_P8R3_TRANSIENT020_V2.txt'
	elif 'P8R3_TRANSIENT010_V2' in irfs:
		isotropicModel = LikelihoodDirectory + '/DiffuseModels/iso_P8R3_TRANSIENT010_V2.txt'
	else:
		print '\n***Error: Unrecognized IRF ***'
		print 'Current options:'
		print 'P8R3_TRANSIENT020_V2'
		print 'P8R3_TRANSIENT010_V2'		
		print 'P8R3_SOURCE_V2'
		print '\nExiting.'

	# Move into the output directory 
	os.chdir(OutputDirectory)

	# Define the pfile directory
	if job_id == None:
		PFILESDirectory = "%s/pfiles_%s/" % (OutputDirectory, sourceName)	
	else:
		PFILESDirectory = "%s/pfiles/" % ScratchDirectory

	# Remove any pre-existing pfiles
	if(os.path.isdir(PFILESDirectory)==True):
		cmd = "rm -r %s" % PFILESDirectory
		os.system(cmd)			

	# Set the new pfiles directory
	setPfilesDirectory(PFILESDirectory)

	# Import the necessary gtapps	
	gtselect = GtApp('gtselect')
	gtmktime = GtApp('gtmktime')
	gtexpmap = GtApp('gtexpmap')
	gtbin = GtApp('gtbin')
	gtltcube = GtApp('gtltcube')
	gtexpcube2 = GtApp('gtexpcube2')
	gtdiffrsp = GtApp('gtdiffrsp')
	gtlike = GtApp('gtlike')
	gttsmap = GtApp('gttsmap')
	gtsrcmaps = GtApp('gtsrcmaps')
	gtmodel = GtApp('gtmodel')
	gtfindsrc = GtApp('gtfindsrc')
	gtsrcprob = GtApp('gtsrcprob')
	gtrspgen = GtApp('gtrspgen')
	gtbkg = GtApp('gtbkg')
	
	# Setup the data type
	if 'P8R3_TRANSIENT010_V2' in irfs:
		dataclass_FT1 = 'P8_P305_ALL'		# Data class
		dataclass_FT2 = 'P8_P305_BASE'		# Data class
		evclass = 64						# Source Class	
		evclassname = 'Transient'			# The base event class. Source class can be filtered later using evclass in gtselect
		evclsmin = 0 						# Transient Class		
		evclsmax = 64 						# Source Class
		evtype = "INDEF"					# Event Type

	elif 'P8R3_TRANSIENT020_V2' in irfs:
		dataclass_FT1 = 'P8_P305_ALL'		# Data class
		dataclass_FT2 = 'P8_P305_BASE'		# Data class
		evclass = 16						# Source Class	
		evclassname = 'Transient'			# The base event class. Source class can be filtered later using evclass in gtselect
		evclsmin = 0 						# Transient Class		
		evclsmax = 16 						# Source Class
		evtype = "INDEF"					# Event Type

	elif 'P8R3_SOURCE_V2' in irfs:
		dataclass_FT1 = 'P8_P305_BASE'		# Data class
		dataclass_FT2 = 'P8_P305_BASE'		# Data class
		evclass = 128						# Source Class
		evclassname = 'Source'				# The base event class. Source class can be filtered later using evclass in gtselect
		evclsmin = 0 						# Transient Class		
		evclsmax = 128 						# Source Class
		evtype = "INDEF"					# Event Type

	else:
		print '\n***Error: Unrecognized IRF ***'


	# Setup data extraction parameters
	radius = ROI						# Degrees		
	astroServerRadius = 30 				# Degrees
	binsize = 0.25						# Degrees
	dt = 86400.0 						# Light curve binning (1 day)

	# Specify the radius outside of which the xml model is fixed to the catalog values
	if fixedModel == True:
		radLim = 0.001					# Degrees
		maxRad = 12
		normsOnly = True
	else:
		# radLim = 7.5					# Degrees
		radLim = 10						# Degrees
		maxRad = 12
		normsOnly = True


	# Define the working files
	ft1file = "%s/ft1_%s.fits" % (OutputDirectory, sourceName)
	ft2file = "%s/ft2_%s.fits" % (OutputDirectory, sourceName)	
	filteredEvents = '%s/ft1_filtered_%s.fits' % (OutputDirectory, sourceName)
	filteredEventsGTI = '%s/ft1_filteredGTI_%s.fits' % (OutputDirectory, sourceName)
	filteredEventsMKT = '%s/ft1_filteredMKT_%s.fits' % (OutputDirectory, sourceName)
	cmap = '%s/cmap_%s_%s_%s.fits' % (OutputDirectory, tmin, tmax, sourceName)
	cmap_HighResolution	= '%s/cmap_HighResolution_%s_%s_%s.fits' % (OutputDirectory, tmin, tmax, sourceName)
	ccube = '%s/ccube_%s_%s_%s.fits' % (OutputDirectory, tmin, tmax, sourceName)
	ltcube = '%s/ltcube_%s_%s_%s.fits' % (OutputDirectory, tmin, tmax, sourceName)
	expmap = '%s/expmap_%s_%s_%s.fits' % (OutputDirectory, tmin, tmax, sourceName)
	expmapFlat = '%s/expmapFlat_%s_%s_%s.fits' % (OutputDirectory, tmin, tmax, sourceName)
	bexpmap = '%s/bexpmap_%s_%s_%s.fits' % (OutputDirectory, tmin, tmax, sourceName)
	bexpmap_allSky = '%s/bexpmap_allSky_%s_%s_%s.fits' % (OutputDirectory, tmin, tmax, sourceName)
	srcmap = '%s/srcmap_%s_%s_%s.fits' % (OutputDirectory, tmin, tmax, sourceName)
	tsmap = '%s/tsmap_%s_%s_%s.fits' % (OutputDirectory, tmin, tmax, sourceName)
	tsmapPNG = '%s/tsmap_%s_%s_%s.png' % (OutputDirectory, tmin, tmax, sourceName)
	regionFile = '%s/%s.reg' % (OutputDirectory, sourceName)		
	modelMap = '%s/modelmap_%s_%s_%s.fits' % (OutputDirectory, tmin, tmax, sourceName)
	gtfindsrcResults = '%s/gtfindsrc_%s_%s_%s.txt' % (OutputDirectory, tmin, tmax, sourceName)
	modelMapPlot = '%s/modelmap_%s_%s_%s.png' % (OutputDirectory, tmin, tmax, sourceName)
	modelMapPlot_annotated = '%s/modelmap_annotated_%s_%s_%s.png' % (OutputDirectory, tmin, tmax, sourceName)
	xmlModel = '%s/Model_%s.xml' % (OutputDirectory, sourceName)
	xmlModel_withoutCandidateSource = '%s/Model_%s_WithoutCandidateSource.xml' % (OutputDirectory, sourceName)
	likelihoodResults = "%s/likelihoodResults_%s_%s_%s.txt" %  (OutputDirectory, tmin, tmax, sourceName)
	likelihoodFitPlot = '%s/likelihoodFit_%s_%s_%s.png' % (OutputDirectory, tmin, tmax, sourceName)
	srcprobs = "%s/srcprobs_%s_%s_%s.fits" % (OutputDirectory, tmin, tmax, sourceName)
	countsMapPlot = "%s/countsMap_%s_%s_%s.png" % (OutputDirectory, tmin, tmax, sourceName)
	srcprobsPlot = "%s/srcprobsMap_%s_%s_%s.png" % (OutputDirectory, tmin, tmax, sourceName)
	phafile = "%s/%s_%s_%s.pha" % (OutputDirectory, sourceName, tmin, tmax)
	rspfile = "%s/%s_%s_%s.rsp" % (OutputDirectory, sourceName, tmin, tmax)
	bakfile = "%s/%s_%s_%s.bak" % (OutputDirectory, sourceName, tmin, tmax)

	# Get the FT1 data 
	if getFT1 == True and getData == True:

		# Setup the FT1 parameters
		FT1_options = {'event-sample' : dataclass_FT1,
				   'output-ft1' : ft1file,
				   'minEnergy' : emin,
				   'maxEnergy' : emax,
				   'minTimestamp' : tmin,
				   'maxTimestamp' : tmax,
				   'ra' : ra,
				   'dec' : dec,
				   'radius' : astroServerRadius}


		# Get the FT1 file		  
		try: 
			print '\nRetrieving the FT1 file...'
			if useDataCatalog == True:
				dataAvailibility_ft1 = dataCatalogQuery(FT1_options, verbose=verbose)
			elif useAstroServer == True:
				astro_query(FT1_options, store='store', verbose=verbose)

		except Exception, message:
			print message
			print traceback.format_exc()
			dataAvailibility_ft1 = False


	else:
		dataAvailibility_ft1 = True

	# Get the FT2 data 
	if getFT2 == True and getData == True:

		# Setup the FT2 parameters
		FT2_options = {'event-sample' : dataclass_FT2,
				   'output-ft2-30s' : ft2file,
				   'minTimestamp' : tmin,
				   'maxTimestamp' : tmax}

		# Get the FT2 file		
		try:  
			print '\nRetrieving the FT1 file...'
			if useDataCatalog == True:
				dataAvailibility_ft2 = dataCatalogQuery(FT2_options, verbose=verbose)
			elif useAstroServer == True:
				astro_query(FT2_options, store='storeft2', verbose=verbose)

		except Exception, message:
			print message
			print traceback.format_exc()
			dataAvailibility_ft2 = False


	else:
		dataAvailibility_ft2 = True


	# Skip all analysis if either the FT1 or FT2 data is unavailable
	if dataAvailibility_ft1 == False or dataAvailibility_ft2 == False:

		generateFiles = False
		performLikelihoodFit = False
		makeModel = False
		makeSpectralFiles = False
		maketsmap = False
		makeModelMap = False
		makeSourceMap = False

		# Register job failure	
		if repositoryJob == True:
			message = "No available data"
			DatabaseTools.registerJobCompletion(source_name, cadence, bin_id, job_id, job_status='FAIL', comment=message, verbose=True)

	# Generating the neccessary working files
	if generateFiles == True:

		timestamp_fileGeneration = time.time()

		try:

			# Select the photons
			print '\nSelecting the photons:'
			gtselect.run(infile=ft1file,
						outfile=filteredEventsMKT,
						ra=ra, dec=dec, rad=radius,
						emin=emin, emax=emax,
						tmin=tmin, tmax=tmax,
						zmax=zmax, evclass=evclass, 
						evclsmax=evclsmax, convtype=-1,
						phasemin=0.0, phasemax=1.0)


			# Check to see if any photons survived the cut			 
			ft1 = astro_fits.open(filteredEventsMKT)
			if ft1['EVENTS'].header['NAXIS2'] == 0:
				print 'No photons survived the gtmktime cut'

				makeModel = False
				performLikelihoodFit = False
				generateFiles = False
				makeSpectralFiles = False
				makeModelMap = False
				makeSourceMap = False
				maketsmap = False

				# Register job failure	
				if repositoryJob == True:
					DatabaseTools.registerJobCompletion(source_name, cadence, bin_id, job_id, job_status='DONE', comment='No photons survived the gtselect cut', verbose=True)


			# Create a GTI filter
			# GTIFilter = "IN_SAA!=T && LIVETIME>0 && (ANGSEP(RA_ZENITH,DEC_ZENITH,%s,%s) + %s < %s)" % (ra, dec, ROI, zmax)

			# Removing the zmax cut as recommended - https://fermi.gsfc.nasa.gov/ssc/data/analysis/documentation/Cicerone/Cicerone_Likelihood/Exposure.html
			GTIFilter = "IN_SAA!=T && LIVETIME>0"

			# Exclude GRB intervals
			if excludeGRBs == True:
				GTIFilter = GTIFilter + " && gtifilter('" + GRBs_gti + "',(START+STOP)/2)"

			# Exclude solar flare intervals
			if excludeSolarFlares == True:

				# ft2 = astro_fits.open(ft2file)
				# METs = (ft2[1].data['START'] + ft2[1].data['STOP']) / 2.0
				# sun_ra = numpy.array([], dtype='float32')
				# sun_dec = numpy.array([], dtype='float32')

				# table = Table.read(ft2file, format='fits')

				# for met in METs:
				# 	sunPosition = getSunPosition(met)
				# 	sun_ra = numpy.append(sun_ra, sunPosition.ra())
				# 	sun_dec = numpy.append(sun_dec, sunPosition.dec())

				# 	sun_ra_column = Table.Column(name='SUN_RA', data=sun_ra)
				# 	sun_dec_column = Table.Column(name='SUN_DEC', data=sun_dec)

				# 	table.add_column(sun_ra_column)
				# 	table.add_column(sun_dec_column)

				# Add the RA_SUN and DEC_SUN columns to the ft2 file
				command = RepositoryDirectory + '/bin/sunpos ' + ft2file
				print "\nAdding sun position to ft2 file:"
				print command
				os.system(command)

				GTIFilter = GTIFilter + " && (angsep(RA_SUN,DEC_SUN,RA_ZENITH,DEC_ZENITH)>115 || gtifilter('" + solarFlares_gti + "',(START+STOP)/2))"


			# Select the good time intervals
			print '\nSelecting the good time intervals:'		
			gtmktime.run(scfile=ft2file,
						filter=GTIFilter,
						roicut='no',
						evfile=filteredEventsMKT,
						outfile=filteredEvents,
						overwrite='yes',
						chatter=3)


			# Check to see if any photons survived the cut			 
			ft1 = astro_fits.open(filteredEvents)
			if ft1['EVENTS'].header['NAXIS2'] == 0:
				print 'No photons survived the gtmktime cut'

				makeModel = False
				performLikelihoodFit = False
				generateFiles = False
				makeSpectralFiles = False
				makeModelMap = False
				makeSourceMap = False

				# Register job failure	
				if repositoryJob == True:
					comment = 'No photons survived the gtmktime cut'
					DatabaseTools.registerJobCompletion(source_name, cadence, bin_id, job_id, job_status='DONE', comment='No photons survived the gtmktime cut', verbose=True)

			else:
				print '\nNumber of photons that the gtmktime cut: %s' % ft1['EVENTS'].data['ENERGY'].size

			# Generate the livetime cube
			print '\nGenerating the livetime cube:'		
			gtltcube.run(evfile=filteredEvents,
						scfile=ft2file,
						outfile=ltcube,
						dcostheta=0.025,
						binsz=1,
						zmax=zmax)


			# Generate an exposure map.  This is for unbinned likelihood only!	
			print '\nGenerating the exposure map:'				
			gtexpmap.run(evfile=filteredEvents,
						scfile=ft2file,
						expcube=ltcube,
						outfile=expmap,
						irfs=irfs,
						srcrad=astroServerRadius,
						nlong=88, nlat=88, nenergies=10, coordsys='CEL')
						# nlong=120, nlat=120, nenergies=37, coordsys='CEL')


			# Generate an exposure map.  This is for unbinned likelihood only!	
			# print '\nGenerating the exposure map:'				
			# gtexpmap.run(evfile=filteredEvents,
			# 			scfile=ft2file,
			# 			expcube=ltcube,
			# 			outfile=expmapFlat,
			# 			irfs=irfs,
			# 			srcrad=astroServerRadius,
			# 			nlong=120, nlat=120, nenergies=2, coordsys='CEL')	
			# 			#nlong=88, nlat=88, nenergies=10, coordsys='CEL')


		except Exception, message:
			print message
			print traceback.format_exc()

			makeModel = False
			performLikelihoodFit = False
			generateFiles = False
			makeSpectralFiles = False
			makeModelMap = False
			makeSourceMap = False

			# Register job failure	
			if repositoryJob == True:
				DatabaseTools.registerJobCompletion(source_name, cadence, bin_id, job_id, comment=message, job_status='FAIL', verbose=True)

	# Create the source model
	if makeModel == True:

		print '\nGenerating the xml model:'
		print "radLim = %s" % radLim
		print "maxRad = %s" % maxRad
		print "normsOnly = %s" % normsOnly
		print "freeVariableSources = %s" % freeVariableSources

		if fixedModel == True:
			if freeVariableSources == False:
				print "Fixing all source to their catalog values"
			else:
				print "Fixing all sources to their catalog values, except variable sources"

		if use4FGL == True:
			mymodel=make4FGLxml.srcList(Catalog4FGL, filteredEvents, xmlModel, DRversion=2)
			mymodel.makeModel(galpropModel, 'GAL_V02', isotropicModel, 'EG_v02', radLim=radLim, maxRad=maxRad, extDir=extendedSourcesDirectory, psForce=False, makeRegion=True, normsOnly=normsOnly, varFree=freeVariableSources, regionFile=regionFile)
		else:
			mymodel=make3FGLxml.srcList(Catalog3FGL, filteredEvents, xmlModel)
			mymodel.makeModel(galpropModel, 'GAL_V02', isotropicModel, 'EG_v02', radLim=radLim, maxRad=maxRad, extDir=extendedSourcesDirectory, psForce=False, makeRegion=True, normsOnly=normsOnly, regionFile=regionFile)

		# Determine the object of interest
		if 'none' in association:

			# Save a copy of this model before adding a candidate source 
			cmd = "cp %s %s" % (xmlModel, xmlModel_withoutCandidateSource)
			os.system(cmd)	

			# Add a condidate point source (the index is fixed by default, use performFreeIndexFit=True to perform a secondary fit with a free index)
			sourceOfInterest = 'CandidateSource'
			addCandidateSource(float(ra), float(dec), xmlModel, fixIndex=False)

		else:

			# Generate the source of interest name
			sourceOfInterest = association

			# Check to see if our associated source is in the xml model.
			SourceRA, SourceDec = extractCoordinates(xmlModel, sourceOfInterest)

			print "\nSetting source of interest to:\n%s @ %s %s" % (sourceOfInterest, SourceRA, SourceDec)

			# Exit if the source of interest could not be located
			if SourceRA == None:
				print '\nCould not locate %s in the xml model.' % sourceOfInterest

				makeModel = False
				performLikelihoodFit = False
				generateFiles = False
				makeSpectralFiles = False
				makeModelMap = False
				makeSourceMap = False
				makeCountsMap = False

				# Register job failure	
				if repositoryJob == True:
					message = 'Could not locate source in the xml model.'
					DatabaseTools.registerJobCompletion(source_name, cadence, bin_id, job_id, comment=message, job_status='FAIL', verbose=True)


	# Generating the neccessary working files
	if generateFiles == True:

		try:

			# Make a counts map from the event data
			print '\nCreating the counts map:'
			gtbin.run(evfile=filteredEvents,
						scfile=ft2file,
						outfile=cmap,
						algorithm='CMAP',
						nxpix=160, nypix=160, binsz=binsize, coordsys='CEL',
						#nxpix=200, nypix=200, binsz=0.2, coordsys='CEL',
						#nxpix=300, nypix=300, binsz=0.2,xcoordsys='CEL',					
						xref=ra, yref=dec, axisrot=0, proj='AIT')

			print '\nCreating the high resolution counts map:'
			gtbin.run(evfile=filteredEvents,
						scfile=ft2file,
						outfile=cmap_HighResolution,
						algorithm='CMAP',
						nxpix=500, nypix=500, binsz=0.1, coordsys='CEL',					
						xref=ra, yref=dec, axisrot=0, proj='AIT')

			# Generate an all sky exposure map.  This is for binned likelihood only, but is also used in the srcmap generation
			if statistic == 'BINNED' or makeModelMap == True or makeSourceMap == True or makeAllSkyExposureMap == True:

				# Make a counts cube from the event data
				print '\nCreating the counts cube:'
				gtbin.run(evfile=filteredEvents,
							scfile=ft2file,
							outfile=ccube,
							algorithm='CCUBE',
							nxpix=160, nypix=160, binsz=binsize, coordsys='CEL',
							#nxpix=200, nypix=200, binsz=0.2, coordsys='CEL',
							xref=ra, yref=dec, axisrot=0, proj='AIT',
							emin=emin, emax=emax, enumbins=30)

				# Generate an exposure map.  This is for binned likelihood only, but is also used in the srcmap generation
				print '\nGenerating the binned exposure map:'				
				gtexpcube2.run(infile=ltcube,
							cmap=ccube,
							outfile=bexpmap,
							irfs=irfs,
							nxpix=400, nypix=400, binsz=binsize, coordsys='CEL',
							xref=ra, yref=dec, axisrot=0, proj='AIT',
							emin=emin, emax=emax, nenergies=30)

				if xref_allSky == None:
					xref_allSky = ra
				if yref_allSky == None:
					yref_allSky = dec

				print '\nGenerating the all sky binned exposure map:'				
				gtexpcube2.run(infile=ltcube,
							cmap=ccube,
							outfile=bexpmap_allSky,
							irfs=irfs,
							nxpix=int(360/binsize), nypix=int(180/binsize), binsz=binsize, coordsys='CEL',
							xref=xref_allSky, yref=yref_allSky, axisrot=0, proj='AIT',
							emin=emin, emax=emax, nenergies=30)


			if skipDiffuseResponse == False:
				# Compute the diffuse response
				print '\nComputing the diffuse response:'				
				gtdiffrsp.run(evfile=filteredEvents,
							scfile=ft2file,
							srcmdl=xmlModel,
							irfs=irfs,
							#evclass=evclass,
							clobber='yes',
							convert='yes')
			else:

				print '\nSkipping diffuse response'

		except Exception, message:
			print message
			print traceback.format_exc()

			performLikelihoodFit = False

			# Register job failure	
			if repositoryJob == True:
				DatabaseTools.registerJobCompletion(source_name, cadence, bin_id, job_id, comment=message, job_status='FAIL', verbose=True)

	# Run an likelihood fit at the initial position
	if performLikelihoodFit == True:

		try:

			print '\nCreating the likelihood object...'

			# Setup the likelihood object for the first pass
			if 'UNBINNED' in statistic:

				# Unbinned likelihood
				print "obs = UnbinnedObs(\'%s\', \'%s\', expMap=\'%s\', expCube=\'%s\', irfs=\'%s\')" % (filteredEvents, ft2file, expmap, ltcube, irfs)
				obs = UnbinnedObs(filteredEvents, ft2file, expMap=expmap, expCube=ltcube, irfs=irfs)

				print "like = UnbinnedAnalysis(obs, \'%s\', optimizer=\'%s\')" % (xmlModel, optimizer)				
				like = UnbinnedAnalysis(obs, xmlModel, optimizer=optimizer)

			else:				

				# Binned likelihood
				print "obs = BinnedObs(\'%s\', \'%s\', expCube=\'%s\', irfs=\'%s\')" % (filteredEvents, ft2file, ltcube, irfs)
				obs = BinnedAnalysis.BinnedObs(filteredEvents, ft2file, expCube=ltcube, irfs=irfs)

				print "like = binnedAnalysis(obs, \'%s\', expMap=\'%s\'. optimizer=\'%s\')" % (xmlModel, bexpmap, optimizer)				
				like = BinnedAnalysis.binnedAnalysis(obs, xmlModel, expMap=bexpmap, optimizer=optimizer)	


			# Set the tolerance type to "relative"
			like.tolType = 1

			# Make sure that the source of interest string matches what appears in like.model.srcNames
			for source in like.sourceNames():
				if sourceOfInterest in source:
					sourceOfInterest = source
					print "\nUsing source of interest name: \'%s\'\n" % sourceOfInterest

			# Remove all 3FGL sources (default = False)
			if removeCatalogSources == True:

				# Remove all FGL sources
				print "\nDeleting FGL sources..."

				for source in like.sourceNames():
					if 'FGL' in source:
						print "Deleting %s" % source
						like.deleteSource(source)

			# Freeze the galactic component (default = False)
			if freezeGalacticComponent == True:

				# Freeze the galactic component
				print "\nFreezing the galactic diffuse component..."

				# Get all free parameters associated with the galactic component
				parameters = like.freePars('GAL_V02')

				# Freeze all parameters associated with the galactic component
				for parameter in parameters:

					# Get the parameter index
					parameterIndex = like.par_index('GAL_V02',parameter.getName())

					# Freeze the parameter
					like.freeze(parameterIndex)

				# systemTime = subprocess.check_output('date', shell=True)
				# print "Timestamp - Freezing galactic component ended at: \n%s" % systemTime

			# Extract the spectral type of the source of interest. There has to be a better way of doing this!
			srcModel = like.model[sourceOfInterest]
			spectralType = srcModel.__str__()
			print(spectralType)


			# Print out the likelihood parameters
			print '\nLikelihood Fit Parameters:'
			print like
			print 'Statistic: %s' % statistic

			# Set the optimizer and associated defaults
			if 'NEWMINUIT' in optimizer:
				optObject = pyLike.NewMinuit(like.logLike)
				covar = True
			elif 'MINUIT' in optimizer: 
				optObject = pyLike.Minuit(like.logLike)
				covar = True
			elif 'DRMNFB':
				optObject = None
				covar = False

			# Perform a pre-fit with all of the variable sources fixed to their catalog values (default=False)
			if performPrefit == True:

				print '\nPre-fitting likelihood model using catalog values...'

				# Finally freeze the spectral parameters for the source of interest
				print "\nFreezing source of interest: %s" % sourceOfInterest
				like = freezeSpectralNormalization(like, sourceOfInterest)

				# Set a default fit tolerance
				fit_tolerance = 0.1
				print '\nFit tolerance = %s\n' % fit_tolerance

				# Fit the model
				logL_catalog = like.fit(verbosity=1, covar=covar, tol=fit_tolerance, optObject=optObject)

				if 'DRMNFB' in optimizer:
					returnCode = 'NA'
				else:
					returnCode = optObject.getRetCode()

				print "%s Return Code: %s" % (optimizer, returnCode)	
				print 'logL = %s' % logL_catalog

				# Extract the likelihood fit results for the source of interest
				try:
					print '\nExtracting fit parameters...\n'
					print like.model[sourceOfInterest]
					ts_fixedIndex = like.Ts(sourceOfInterest)
				except:
					ts_fixedIndex = 'NA'

				# Extract and save the likelihood fit results for the galactic and isotropic components
				print like.model['GAL_V02']
				index = like.par_index('GAL_V02', 'Prefactor')
				galacticNormalization_fixedIndex = like[index].value()

				print like.model['EG_v02']
				index = like.par_index('EG_v02', 'Normalization')
				isotropicNormalization_fixedIndex = like[index].value()

				# Thaw the source of interest
				print "\nThawing source of interest: %s" % sourceOfInterest
				like = thawSpectralNormalization(like, sourceOfInterest)

				print "Done."

				# # Thaw sources based on the pre-fit TS value
				# ts_sourceOfInterest = like.Ts(sourceOfInterest)
				# if ts_sourceOfInterest >= tsMin:
				# 	print "%s - TS = %0.2f" % (sourceOfInterest, ts_sourceOfInterest)
				# 	like = thawSpectralIndex(like, sourceOfInterest)
				# else:
				# 	print "%s - TS = %0.2f, skipping spectral index" % (sourceOfInterest, ts_sourceOfInterest)

			# Setup the fit iteration
			# fit_tolerances = [1, 0.1, 0.01, 0.001]		
			# fit_tolerances = [0.001, 0.01, 0.1, 1]
			# fit_tolerances = [1e-8, 1e-6, 1e-4, 1e-2]		
			# fit_tolerances = [1, 1e-2, 1e-4, 1e-8]			
			fit_tolerances = [1, 1e-4, 1e-8]			

			like_previous = None
			returnCode_previous = None
			fit_tolerance = None

			print '\nPerforming an iterative likelihood fit...'

			# Performing the fit iteratively to increasing tolerance
			for fit_tolerance in fit_tolerances:

				print '\nFit tolerance = %s' % fit_tolerance

				if fit_tolerance == fit_tolerances[-1]:
					verbosity = 1
				else:
					verbosity = 0

				# Perform the likelihood fit
				print "\nPerforming likelihood fit..."
				logL_fixedIndex = like.fit(verbosity=verbosity, covar=covar, tol=fit_tolerance, optObject=optObject)
				print 'Done.\n'

				if 'DRMNFB' in optimizer:
					returnCode_fixedIndex = 'NA'
				else:
					returnCode_fixedIndex = optObject.getRetCode()

				print "%s Return Code (Fixed Index): %s" % (optimizer, returnCode_fixedIndex)	
				print 'logL (Fixed Index) = %s' % logL_fixedIndex	

				# # The current fit did not converge, but the previous one did, so break and use the previous fit
				# if returnCode_fixedIndex != 0 and like_previous != None:
				# 	like = like_previous
				# 	returnCode_fixedIndex = returnCode_previous
				# 	fit_tolerance = fit_tolerance_previous
				# 	break

				# # The current fit converged and the the previous fit didn't converge (or this is the first fit)
				# if returnCode_fixedIndex == 0 and like_previous == None:
				# 	like_previous = like
				# 	returnCode_previous = returnCode_fixedIndex
				# 	fit_tolerance_previous = fit_tolerance

				# # The fit did not converge and the the previous fit also didn't converge (or this is the first fit)
				# if returnCode_fixedIndex != 0 and like_previous == None:
				# 	like_previous = None
				# 	returnCode_previous = None
				# 	fit_tolerance_previous = None

				# # if returnCode_fixedIndex == 0:
				# # 	break


			# Save the fixed index xml file
			like.writeXml(xmlFile=xmlModel)


			# # Check to see if the spectral index is at the fitting bounds 	<--- No longer needed after the first fit because the spectral index is now fixed
			# if resetUnboundIndexValues == True and isSpectralIndexAtBounds(like, sourceOfInterest) == True:

			# 	# Set the spectral index of the source of interest to its catalog value
			# 	print "\nResetting spectral index of source of interest to catalog value."
			# 	like = setSpectralIndexValue(like, sourceOfInterest, index_catalogValue)

			# 	# Freeze the spectral index
			# 	print "\nFreezing the index of the source of interest."
			# 	like = freezeSpectralIndex(like, sourceOfInterest)

			# 	# Perform a final fit with the frozen spectral index
			# 	print "\nRe-fitting likelihood model using catalog spectral index..."
			# 	print '\nFit tolerance = %s\n' % fit_tolerance
			# 	logL = like.fit(verbosity=1, covar=covar, tol=fit_tolerance, optObject=optObject)


			# Delete unconstrained sources and refit, but only if the fit didn't converge on the first try
			if removeWeakSources == True and returnCode_fixedIndex != 0:

				print "\nDeleting unconstrained sources..."

				# Extract the source details
				sourceDetails = {}
				print "\nSource: Final TS"
				for source in like.sourceNames():
					ts_source = like.Ts(source)
					print "%s: %s" % (source, ts_source)
					sourceDetails[source] = ts_source

				for source, ts_source in sourceDetails.iteritems():
					if (ts_source < tsCutoff):
						if sourceOfInterest not in source and 'GAL_V02' not in source and 'EG_v02' not in source:
							print "Deleting %s" % source
							like.deleteSource(source)

				# Set the optimizer
				if 'NEWMINUIT' in optimizer:
					optObject = pyLike.NewMinuit(like.logLike)
				else:
					optObject = pyLike.Minuit(like.logLike)

				# Performing the fit
				print '\nRe-fitting likelihood model...'
				logL_fixedIndex = like.fit(verbosity=1, covar=True, tol=0.001, optObject=optObject)
				print 'Done.\n'

				returnCode_fixedIndex = optObject.getRetCode()
				print "%s Return Code (Fixed Index): %s" % (optimizer, optObject.getRetCode())			
				print 'logL (Fixed Index) = %s' % logL_fixedIndex	

			# Extract the likelihood fit results for the source of interest
			try:
				print '\nExtracting fit parameters...\n'
				print like.model[sourceOfInterest]
				ts_fixedIndex = like.Ts(sourceOfInterest)
			except:
				ts_fixedIndex = 'NA'

			# Extract and save the likelihood fit results for the galactic and isotropic components
			print like.model['GAL_V02']
			index = like.par_index('GAL_V02', 'Prefactor')
			galacticNormalization_fixedIndex = like[index].value()

			print like.model['EG_v02']
			index = like.par_index('EG_v02', 'Normalization')
			isotropicNormalization_fixedIndex = like[index].value()


			# Display the best fit parameters and/or calculate the upper limits
			if float(ts_fixedIndex) >= float(tsMin_fluxExtraction): 

				# Extract the flux estimation
				photonFlux_fixedIndex, photonFluxError_fixedIndex, energyFlux_fixedIndex, energyFluxError_fixedIndex = extractFluxEstimation(like, sourceOfInterest, emin=emin, emax=emax)

				# Extract the spectral information
				photonIndex_fixedIndex, photonIndexError_fixedIndex = extractSpectralParameters(like, sourceOfInterest, emin=emin, emax=emax)

				# Print the maximum likelihood results
				print "\nTS (Fixed Index): %.2f" % ts_fixedIndex
				print "Ra Dec: %.3f %.3f" % (float(ra), float(dec))
				print "Photon Index (Fixed Index): %.2f +/- %.2f" % (photonIndex_fixedIndex, photonIndexError_fixedIndex)
				print "Photon Flux (Fixed Index): %.2e +/- %.2e" % (photonFlux_fixedIndex, photonFluxError_fixedIndex)			
				print "Energy Flux (Fixed Index): %.2e +/- %.2e" % (energyFlux_fixedIndex, energyFluxError_fixedIndex)			

				# Save the likelihood results
				output = open(likelihoodResults, 'w')
				output.write("Likelihood Results\n")
				output.write("TS: %.2f\n" % like.Ts(sourceOfInterest))
				output.write("RaDec: %.3f %.3f +/- %.3f\n" % (float(ra), float(dec), 0))
				output.write("photonIndex: %.2f +/- %.2f\n" % (photonIndex_fixedIndex, photonIndexError_fixedIndex))
				output.write("photonFlux: %.2e +/- %.2e\n" % (photonFlux_fixedIndex, photonFluxError_fixedIndex))
				output.write("energyFlux: %.2e +/- %.2e\n" % (energyFlux_fixedIndex, energyFluxError_fixedIndex))
				output.write("Spectral Index: Fixed\n")
				output.close()

			else:

				# Set some default result values
				photonFlux_fixedIndex = None
				photonFluxError_fixedIndex  = None
				energyFlux_fixedIndex  = None
				energyFluxError_fixedIndex  = None
				# photonIndex_fixedIndex = None
				# photonIndexError_fixedIndex = None

				# Extract the spectral information (catalog value for the fixed index fit)
				photonIndex_fixedIndex, photonIndexError_fixedIndex = extractSpectralParameters(like, sourceOfInterest, emin=emin, emax=emax)

			if float(ts_fixedIndex) < float(tsMin_upperLimits):

				if useProfileLikelihoodUL == True:
					photonFluxUpperLimit95, energyFluxUpperLimit95 = calculateProfileLikelihoodUpperLimits(like, sourceOfInterest, emin=emin, emax=emax)

				if useBayesianUL == True:
					photonFluxUpperLimit95, energyFluxUpperLimit95 = calculateBayesianUpperLimits(like, sourceOfInterest, emin=emin, emax=emax)

				# Print the maximum likelihood results
				print "\nTS (Fixed Index): %.2f" % like.Ts(sourceOfInterest)
				print "Ra Dec: %.3f %.3f" % (float(ra), float(dec))

				if photonFluxUpperLimit95 is not None:
					print "Photon Flux Upper Limit: %s ph cm-2 s-1" % photonFluxUpperLimit95
				else:
					print "Photon Flux Upper Limit: None"

				if energyFluxUpperLimit95 is not None:
					print "Energy Flux Upper Limit: %s MeV cm-2 s-1" % energyFluxUpperLimit95
				else:
					print "Energy Flux Upper Limit: None"



				# Save the likelihood results
				print '\nSaving results to:\n%s' % likelihoodResults
				output = open(likelihoodResults, 'w')
				output.write("Likelihood Results\n")
				output.write("TS (Fixed Index): %.2f\n" % like.Ts(sourceOfInterest))
				output.write("RaDec: %.3f %.3f +/- %.3f\n" % (float(ra), float(dec), 0))

				if photonFluxUpperLimit95 is not None:
					output.write("photonFluxUpperLimit: %s ph cm-2 s-1\n" % photonFluxUpperLimit95)

				if energyFluxUpperLimit95 is not None:
					output.write("energyFluxUpperLimit: %s MeV cm-2 s-1\n" % energyFluxUpperLimit95)		

				output.close()

			else:

				# Set some default result values
				photonFluxUpperLimit95 = None
				energyFluxUpperLimit95 = None	


			# Free the index of the candidate source and refit if TS > 9 and if they were originally frozen
			if performFreeIndexFit == True:

				# print "\nPerforming a free index fit..." 
				print '\nPerforming a free index iterative likelihood fit...'

				# Freeze all sources at their current values
				# print "\nFreeze all sources..."
				like = freezeAllSources(like, excludeSource=sourceOfInterest)
				# print "Done."

				# Free the photon index
				print "\nFreeing candidate source..."
				like = thawSpectralIndex(like, sourceOfInterest)
				print "Done."

				# Set the optimizer
				if 'NEWMINUIT' in optimizer:
					optObject = pyLike.NewMinuit(like.logLike)
				else:
					optObject = pyLike.Minuit(like.logLike)

				# Setup the fit iteration
				# fit_tolerances = [1, 0.1, 0.01, 0.001]		
				# fit_tolerances = [1, 1e-2, 1e-4, 1e-8]			
				fit_tolerances = [1, 1e-4, 1e-8]			

				# Performing the fit iteratively to increasing tolerance
				for fit_tolerance in fit_tolerances:

					print '\nFit tolerance = %s' % fit_tolerance

					if fit_tolerance == fit_tolerances[-1]:
						verbosity = 1
					else:
						verbosity = 0

					# # Setting a new fit tolerance for the free index fit
					# fit_tolerance = 1e-3

					# Performing the likelihood fit for the free index model
					# print '\nRe-fitting likelihood model...'
					# print '\nFit tolerance = %s' % fit_tolerance
					print "\nPerforming likelihood fit..."
					logL_freeIndex = like.fit(verbosity=verbosity, covar=True, tol=fit_tolerance, optObject=optObject)
					print 'Done.\n'

					# Get the return code
					if 'DRMNFB' in optimizer:
						returnCode_freeIndex = 'NA'
					else:
						returnCode_freeIndex = optObject.getRetCode()

					print "%s Return Code (Free Index): %s" % (optimizer, optObject.getRetCode())			
					print 'logL (Free Index) = %s' % logL_freeIndex	
					print 'delta logL = %s' % (logL_fixedIndex - logL_freeIndex)


				# Extract the likelihood fit results for the source of interest
				print '\nExtracting fit parameters...\n'
				print like.model[sourceOfInterest]
				ts_freeIndex = like.Ts(sourceOfInterest)

				# Extract and save the likelihood fit results for the galactic and isotropic components
				print like.model['GAL_V02']
				index = like.par_index('GAL_V02', 'Prefactor')
				galacticNormalization_freeIndex = like[index].value()

				print like.model['EG_v02']
				index = like.par_index('EG_v02', 'Normalization')
				isotropicNormalization_freeIndex = like[index].value()


				# Display the best fit parameters and/or calculate the upper limits
				if float(ts_freeIndex) >= float(tsMin_fluxExtraction): 

					# Extract the flux estimation
					photonFlux_freeIndex, photonFluxError_freeIndex, energyFlux_freeIndex, energyFluxError_freeIndex = extractFluxEstimation(like, sourceOfInterest, emin=emin, emax=emax)

					# Extract the spectral information
					photonIndex_freeIndex, photonIndexError_freeIndex = extractSpectralParameters(like, sourceOfInterest, emin=emin, emax=emax)

					# Print the maximum likelihood results
					print "\nTS (Free Index): %.2f" % ts_freeIndex
					print "Ra Dec: %.3f %.3f" % (float(ra), float(dec))
					print "Photon Index (Free Index): %.2f +/- %.2f" % (photonIndex_freeIndex, photonIndexError_freeIndex)
					print "Photon Flux (Free Index): %.2e +/- %.2e" % (photonFlux_freeIndex, photonFluxError_freeIndex)			
					print "Energy Flux (Free Index): %.2e +/- %.2e" % (energyFlux_freeIndex, energyFluxError_freeIndex)			

					# Save the likelihood results
					output = open(likelihoodResults, 'w')
					output.write("Likelihood Results\n")
					output.write("TS: %s\n" % like.Ts(sourceOfInterest))
					output.write("RaDec: %.3f %.3f +/- %.3f\n" % (float(ra), float(dec), 0))
					output.write("photonIndex: %s +/- %s\n" % (photonIndex_freeIndex, photonIndexError_freeIndex))
					output.write("photonFlux: %s +/- %s\n" % (photonFlux_freeIndex, photonFluxError_freeIndex))
					output.write("energyFlux: %s +/- %s\n" % (energyFlux_freeIndex, energyFluxError_freeIndex))
					output.write("Spectral Index: Free\n")
					output.close()

				else:

					# Print the maximum likelihood results
					print "\nTS (Free Index): %.2f" % ts_fixedIndex
					print "Ra Dec: %.3f %.3f" % (float(ra), float(dec))

					# Set some default result values
					photonFlux_freeIndex = None
					photonFluxError_freeIndex  = None
					energyFlux_freeIndex  = None
					energyFluxError_freeIndex  = None
					photonIndex_freeIndex = None
					photonIndexError_freeIndex = None

			# Calculating the probability that a photon is associated with the source
			if makePhotonProbs == True:
				print '\nCalculating photon probabilities:'					
				try:
					gtsrcprob.run(evfile=filteredEvents,
								scfile=ft2file,
								outfile=srcprobs,
								srcmdl=xmlModel,
								irfs=irfs,
								evtype="INDEF",
								mode="ql",
								evtable="EVENTS",
								sctable="SC_DATA")

				except Exception, message:
					print message
					print traceback.format_exc()	

			else:
				srcprobs = None

			# Generate a photon map
			if makePhotonMap == True:
				try:

					print "\nCreating photon map..."
					# CountsMap.make(filteredEvents, ra, dec, x11=False, Hist=False, sourceName=sourceName, outfile=countsMapPlot)
					PhotonMap.make(filteredEvents, ra, dec, x11=False, Hist=False, sourceName=sourceName, outfile=countsMapPlot)

					print "\nCreating gtsrcprob map..."
					# CountsMap.make(filteredEvents, ra, dec, x11=False, Hist=False, sourceName=sourceName, outfile=srcprobsPlot, srcprobs=srcprobs, plotSourceProbs=True)
					PhotonMap.make(filteredEvents, ra, dec, x11=False, Hist=False, sourceName=sourceName, outfile=srcprobsPlot, srcprobs=srcprobs, plotSourceProbs=True)

				except Exception, message:
					print message
					print traceback.format_exc()	


		except Exception, message:
			print message
			print traceback.format_exc()

			# Register job failure	
			if repositoryJob == True:
				DatabaseTools.registerJobCompletion(source_name, cadence, bin_id, job_id, comment=message, job_status='FAIL', verbose=True)

				# Make sure the remaining actions are disabled
				plotFit = False
				makeSpectralFiles = False
				maketsmap = False
				makeModelMap = False
				makeSourceMap = False
				makeCountsMap = False
				performLikelihoodFit = False


	# Plot the counts spectrum fit
	if performLikelihoodFit == True and plotFit == True:

		try:

			# Make sure matplotlib has been successfully imported
			import matplotlib.pylab as plot

			# Make the plot look pretty
			plot.rc('font',**{'size':12,'weight':'medium'})
			plot.rcParams['xtick.major.width'] = 1.2
			plot.rcParams['xtick.minor.width'] = 1.2
			plot.rcParams['ytick.major.width'] = 1.2
			plot.rcParams['ytick.minor.width'] = 1.2
			plot.rc('axes', linewidth=1.2)
			plot.rcParams['figure.figsize'] = 10, 6.39
			plot.rcParams['legend.fontsize'] = 12
			plot.rc('font', family='sans-serif') 
			plot.rc('font', serif='Helvetica') 	

			# Make the plot
			plot.figure(figsize=(10, 6.39))

			# Set the plot labels
			plot.xlabel('Energy (MeV)')
			plot.ylabel('Counts')

			# Extract the energy range
			energy = (like.energies[:-1] + like.energies[1:])/2.

			# Extract and plot the model contributions
			sum_model = numpy.zeros_like(like._srcCnts(like.sourceNames()[0]))

			numberOfSources = 0
			for source in like.sourceNames():
				sum_model = sum_model + like._srcCnts(source)

				if sourceOfInterest not in source and 'EG_v02' not in source and 'GAL_V02' not in source:
					plot.loglog(energy,like._srcCnts(source), label="_nolegend_")
				elif sourceOfInterest in source:
					plot.loglog(energy,like._srcCnts(source), label="Candidate Source", color='#3e4d8b')
				elif 'EG_v02' in source:
					plot.loglog(energy,like._srcCnts(source), label="EG_v02", color='green')
				elif 'GAL_V02' in source:
					plot.loglog(energy,like._srcCnts(source), label="GAL_V02", color='green')

				numberOfSources = numberOfSources + 1

			plot.loglog(energy,sum_model, label='Total Model', color='black')

			# Plot the errors
			counts = like._Nobs()
			counts_error = numpy.array(numpy.sqrt(like._Nobs()))
			counts_error2 = counts_error
			counts_error2[counts_error>=counts] = counts[counts_error>=counts]*.999999
			plot.errorbar(energy, counts, yerr=counts_error, fmt='o', label='Counts')

			# Set the plot limits
			# plot.ylim(1e-2,1e3)
			plot.ylim(1e-2,numpy.max(counts)*10)
			plot.xlim((emin,emax))

			# Add a legend
			if numberOfSources < 30:
				plot.legend(loc=1, fontsize='x-small')

			plot.legend(loc=1, numpoints=1, scatterpoints=1, fontsize='x-small')

			# Add a title
			plot.title(sourceName, size=12)

			# Save the plot
			print '\nSaving likelihood fit plot to:\n%s' % likelihoodFitPlot
			plot.savefig(likelihoodFitPlot, bbox_inches='tight')


			# # Extract the energy range
			# E = (like.energies[:-1] + like.energies[1:])/2.

			# # Extract and plot the model contributions
			# sum_model = numpy.zeros_like(like._srcCnts(like.sourceNames()[0]))

			# numberOfSources = 0
			# for sourceName in like.sourceNames():
			# 	sum_model = sum_model + like._srcCnts(sourceName)
			# 	plot.loglog(E,like._srcCnts(sourceName), label=sourceName[1:])
			# 	numberOfSources = numberOfSources + 1

			# plot.loglog(E,sum_model, label='Total Model')

			# # Plot the errors
			# y = like._Nobs()
			# yerr = numpy.array(numpy.sqrt(like._Nobs()))
			# yerr2 = yerr
			# yerr2[yerr>=y] = y[yerr>=y]*.999999
			# # plot.errorbar(E,like._Nobs(), yerr=numpy.sqrt(like._Nobs()), fmt='o', label='Counts')
			# plot.errorbar(E, y, yerr=yerr, fmt='o', label='Counts')

			# # Add a legend
			# if numberOfSources < 30:
			# 	plot.legend(loc=1, fontsize='xx-small')

			# # Save the plot
			# print '\nSaving likelihood fit plot to:\n%s' % likelihoodFitPlot
			# plot.savefig(likelihoodFitPlot, dpi=72)

		except Exception, message:
			print message
			print traceback.format_exc()

	# Create the optional pha, rsp, and bak files
	if makeSpectralFiles == True:

		try:

			# Make a pha file from the event data
			print '\nCreating the pha file:'
			gtbin.run(evfile=filteredEvents,
						scfile=ft2file,
						outfile=phafile,
						algorithm='PHA1',
						# ebinalg='LOG', emin=emin, emax=emax, enumbins=10, ebinfile='NONE',
						# tbinalg='LIN', tstart=tmin, tstop=tmax, dtime=1000.0, tbinfile='NONE',
						ebinalg='LOG', emin=emin, emax=emax, enumbins=10,
						tbinalg='LIN', tstart=tmin, tstop=tmax, dtime=1000.0,
						snratio=0.0, lcemin=0.0, lcemax=0.0, nxpix=240, nypix=240,
						binsz=0.1, coordsys='CEL', xref=ra, yref=dec, axisrot=0.0,
						rafield='RA', decfield='DEC', proj='CAR', hpx_ordering_scheme='RING', hpx_order=3, hpx_ebin='yes',
						evtable='EVENTS', sctable='SC_DATA', efield='ENERGY', tfield='TIME', mode='ql')		

			# Make a response file
			print '\nCreating the rsp file:'
			gtrspgen.run(specfile=phafile,
						scfile=ft2file,
						outfile=rspfile,
						respalg='PS',
						resptpl='DEFAULT',
						irfs=irfs,
						mode='ql',
						phinumbins=1,
						time=0.0, thetacut=70.0, dcostheta=0.05,
						# emin=emin, emax=emax, enumbins=10, denergy=50.0, ebinalg='LOG', ebinfile='NONE',
						emin=emin, emax=emax, enumbins=10, denergy=50.0, ebinalg='LOG',
						sctable='SC_DATA', efield='ENERGY')		

			# make a background file
			print '\nCreating the bak file:'
			gtbkg.run(phafile=phafile,
						scfile=ft2file,
						outfile=bakfile,
						sctable='SC_DATA',
						expcube=ltcube,
						expmap=expmap,
						irfs=irfs,
						evtype=evtype,
						srcmdl=xmlModel,
						target='CandidateSource',
						chatter=4,
						debug='yes',
						gui='no',
						mode='h')


		except Exception, message:
			print message
			print traceback.format_exc()

	# Make the ts map
	if maketsmap == True:

		if 'UNBINNED' in statistic:
			countsMap_tsMap = cmap
		else:
			countsMap_tsMap = ccube

		# Generate a tsmap
		print "\nCalling gttsmap..."
		gttsmap.run(evfile=filteredEvents,
					scfile=ft2file,
					expmap=expmap,
					expcube=ltcube,
					cmap=countsMap_tsMap,
					# bexpmap=bexpmap,
					srcmdl=xmlModel_withoutCandidateSource,
					outfile=tsmap,
					irfs=irfs,
					statistic=statistic,
					optimizer=optimizer,
					#ftol=1e-5,
					nxpix=int(float(dra)/float(tsmapBinSize)), nypix=int(float(ddec)/float(tsmapBinSize)), binsz=tsmapBinSize, coordsys='CEL',
					xref=ra, yref=dec, proj='AIT')

		# Plot the ts map
		fig=aplpy.FITSFigure(tsmap)
		fig.show_colorscale(cmap = "jet", stretch='linear')

		# Add a title
		fig.add_label(0.5, 1.05, sourceName, relative=True, size='large')

		# Add a color
		fig.add_colorbar()
		fig.colorbar.set_location('right')
		fig.colorbar.set_width(0.2)  
		fig.colorbar.set_pad(0.05) 
		fig.add_grid()
		fig.axis_labels.set_font(size='large', weight='medium', stretch='normal', family='sans-serif', style='normal', variant='normal')

		# Tick labels:
		fig.tick_labels.show()
		fig.tick_labels.show_x()
		fig.tick_labels.show_y()
		fig.tick_labels.set_xformat('ddd:dd')
		fig.tick_labels.set_yformat('ddd:dd')

		# Overplot the region file
		if os.path.isfile(regionFile):

			# Get the center of the image. Temporary fix for display regions, since we draw labels only if source are inside the image
			hdulist = astro_fits.open(tsmap)
			xpix_size=abs(float(hdulist[0].header['CDELT1']))
			xpix_ref=float(hdulist[0].header['CRPIX1'])
			xpix_ref_x=float(hdulist[0].header['CRVAL1'])
			npix_x=float(hdulist[0].header['NAXIS1'])
			ypix_size=abs(float(hdulist[0].header['CDELT2']))
			ypix_ref=float(hdulist[0].header['CRPIX2'])
			ypix_ref_y=float(hdulist[0].header['CRVAL2'])
			npix_y=float(hdulist[0].header['NAXIS2'])
			xmin=xpix_ref_x-xpix_size*(xpix_ref)
			xmax=xpix_ref_x+xpix_size*(npix_x-xpix_ref)
			ymin=ypix_ref_y-ypix_size*(ypix_ref)
			ymax=ypix_ref_y+ypix_size*(npix_y-ypix_ref)
			hdulist.close()

			#read the ds9 region file manually and plot the stuff
			#see http://matplotlib.org/api/markers_api.html#module-matplotlib.markers for marker styles
			print "\nSuperimposing ds9 region..."
			with open(regionFile, 'r') as file:
				for line in file:
					line=line.strip()
					if 'point' not in line:
						continue
					if ";" in line:
							coord=line.split("#")[0].split(";")[0]
							ra, dec=line.split("#")[0].split(";")[1].replace("point(", "").replace(")", "").split(",")
							# name=line.split("{")[-1].replace(" ", "").replace("}", "")
							name=line.split("{")[-1].replace("}", "")
							if coord!="J2000":
								print "pyapp.fitstopng: region support is experimental, only J2000 ra-dec is implemented."
								fig.save(outfile)
								return
					else:
						ra, dec=line.split("#")[0].replace("point(", "").replace(")", "").split(",")
						# name=line.split("{")[-1].replace(" ", "").replace("}", "")
						name=line.split("{")[-1].replace("}", "")					
						xmin, xmax, ymin, ymax=0., 360., -90., 90.      #temporary hack for different format of region files

					# Make sure the coordinates are floats
					ra = float(ra)
					dec = float(dec)

					# Only plot sources that are within the image area
					if (float(ra)>xmin) and (float(ra)<xmax) and (float(dec)>ymin) and (float(dec)<ymax):
						print "adding source", name, " at (ra=%f, dec=%f) deg" % (ra, dec) 
						fig.show_markers(ra, dec, edgecolor='black', facecolor='black', marker='x', alpha=0.6, s=40, linewidths=1.5, clip_on=True)
						fig.add_label(ra, dec-0.35, name, color='black', clip_on=True, alpha=0.6)
						# fig.show_markers(ra, dec, edgecolor='black', facecolor='white', marker='x', alpha=1, s=40, linewidths=1.5)
						# fig.add_label(ra, dec-0.2, name, color='black')


		try:

			import matplotlib.pylab as plot

			# Get the ts map data
			fits_tsmap = astro_fits.open(tsmap)
			tsmap_data = fits_tsmap[0].data

			# Get the max TS value
			maxTS = numpy.amax(numpy.array(tsmap_data))	

			# Make sure the max TS value is positive
			maxTS = numpy.abs(maxTS) 

			# Determine the location of max TS (Note that the x and y coordinates are returned inverted)
			index_y, index_x = numpy.where(tsmap_data == tsmap_data.max())

			# Get the RA and Dec coordinates associated with the x and y pixel coordinates
			w = WCS(tsmap)
			ra_maxTS, dec_maxTS = w.all_pix2world(index_x, index_y, 0)

			# Compute Contours Levels
			print "computing 90% contour"
			maxts=numpy.amax(numpy.array(fig._data))
			
			# Define the delta ts that corresponds to a certain confedence level. check here for info http://seal.web.cern.ch/seal/documents/minuit/mnerror.pdf 
			# loglikestep = 2.30	# 68%	
			loglikestep = 4.61		# 90%		
			# loglikestep=5.99      # 95% 

			# Set the contour level
			contour_levels = [maxts-loglikestep]  
			lstyles = ["dashed"]  #, "dashed", "dashdot", "solid", "dotted"]

			# Plot the contour levels
			contours = fig.show_contour(tsmap, levels=contour_levels, colors="black", linestyles=lstyles, interpolation='cubic')

			# Extract the contour pixel coordinates
			contourObject = plot.contour(tsmap_data, levels=[maxTS-loglikestep], alpha=0)

			# # Extract the 90% contour data
			# contourLine90 = numpy.array(contourObject.allsegs[0])[0]
			# contourLine90_x = contourLine90[:,0]
			# contourLine90_y = contourLine90[:,1]

			# # Get the wcs from the ts map
			# w = WCS(tsmap)

			# # Convert the contour pixel coordinates to world coordinates
			# contourLine90_ra, contourLine90_dec = w.all_pix2world(contourLine90_x, contourLine90_y, 0)

			# # Calculate the angular seperation between the contour coordinates and the max ts coordinate
			# angularDistances90 = angularSeperation(contourLine90_ra, contourLine90_dec, ra_maxTS, dec_maxTS)

			# # Using the median angular seperation as the error
			# errorRadius90 = round(numpy.median(angularDistances90), 3)


			# Extract the contour data and only accept the path that contains the maximum TS
			for contourLine in contourObject.allsegs[0]:

				# Get the x and y coordinates of the contour 
				contourLine_x = contourLine[:,0]
				contourLine_y = contourLine[:,1]

				# Convert the contour pixel coordinates to world coordinates
				contourLine_ra, contourLine_dec = w.all_pix2world(contourLine_x, contourLine_y, 0)

				# Calculate the angular seperation between the contour coordinates and the max ts coordinate
				angularDistances = angularSeperation(contourLine_ra, contourLine_dec, ra_maxTS, dec_maxTS)

				# Using the median angular seperation as the error
				errorRadius90 = round(numpy.median(angularDistances), 3)

				path = Path(zip(contourLine_ra, contourLine_dec))
				# patch = patches.PathPatch(path, color='blue', facecolor='blue', alpha=0.5)

				# Only accept the contour that contains the maximum TS
				if path.contains_point((ra_maxTS, dec_maxTS)) == True:
					break
				else:
					continue


			# Add an annotation bubble
			plot.annotate("Max TS = %s\nDuration = %ss\nRA = %s, Dec = %s\nError = +/- %s (90%%)" % (round(maxTS,2), tmax-tmin, round(ra_maxTS, 3), round(dec_maxTS, 3), errorRadius90), xy=(.12,.09), xycoords='figure fraction', xytext=(.12,.09), textcoords='figure fraction', ha='left', va='bottom', fontsize=11, bbox=dict(boxstyle='round,pad=0.4', fc='w', alpha=0.85))#, arrowprops=dict(arrowstyle='->', connectionstyle='arc3,rad=1e-10',color='b'))


		except Exception, message:
			print message
			print traceback.format_exc()


		# Save
		fig.save(tsmapPNG)
		fig.close()
		print "\nTS map image saved to", tsmapPNG

	# Generate a source map of the best fit likelihood model
	if makeModelMap == True or makeSourceMap == True:

		# Generate a source map of the best fit likelihood model
		print '\nGenerating a source map:'
		try:
			gtsrcmaps.run(scfile=ft2file,
							cmap=ccube,
							expcube=ltcube,
							srcmdl=xmlModel,
							outfile=srcmap,
							bexpmap=bexpmap_allSky,
							irfs=irfs,
							emapbnds='no')
		except Exception, message:
			print message
			print traceback.format_exc()

	# Generate a model map of the best fit likelihood model
	if makeModelMap == True:

		# Generate model map of the best fit likelihood model	
		print '\nGenerating a model map:'	
		try:	
			gtmodel.run(srcmaps=srcmap,
							srcmdl=xmlModel,
							outfile=modelMap,
							irfs=irfs,
							expcube=ltcube,
							bexpmap=bexpmap_allSky)
		except Exception, message:
			print message
			print traceback.format_exc()

		# Plot the model map without catalog annotations (using basemap)
		try:

			fig=aplpy.FITSFigure(modelMap)
			fig.show_colorscale(cmap = "jet", stretch='log')

			# Add a title
			fig.add_label(0.5, 1.05, sourceName, relative=True, size='large')
			fig.add_grid()

			# # Add a color
			# fig.add_colorbar()
			# fig.colorbar.set_location('right')
			# fig.colorbar.set_width(0.2)  
			# fig.colorbar.set_pad(0.05) 
			# fig.axis_labels.set_font(size='large', weight='medium', stretch='normal', family='sans-serif', style='normal', variant='normal')

			# Tick labels:
			fig.tick_labels.show()
			fig.tick_labels.show_x()
			fig.tick_labels.show_y()
			fig.tick_labels.set_xformat('ddd:dd')
			fig.tick_labels.set_yformat('ddd:dd')


			# Overplot the region file
			if os.path.isfile(regionFile):

				# Get the center of the image. Temporary fix for display regions, since we draw labels only if source are inside the image
				hdulist = astro_fits.open(modelMap)
				xpix_size=abs(float(hdulist[0].header['CDELT1']))
				xpix_ref=float(hdulist[0].header['CRPIX1'])
				xpix_ref_x=float(hdulist[0].header['CRVAL1'])
				npix_x=float(hdulist[0].header['NAXIS1'])
				ypix_size=abs(float(hdulist[0].header['CDELT2']))
				ypix_ref=float(hdulist[0].header['CRPIX2'])
				ypix_ref_y=float(hdulist[0].header['CRVAL2'])
				npix_y=float(hdulist[0].header['NAXIS2'])
				xmin=xpix_ref_x-xpix_size*(xpix_ref)
				xmax=xpix_ref_x+xpix_size*(npix_x-xpix_ref)
				ymin=ypix_ref_y-ypix_size*(ypix_ref)
				ymax=ypix_ref_y+ypix_size*(npix_y-ypix_ref)
				hdulist.close()

				#read the ds9 region file manually and plot the stuff
				print "\nSuperimposing ds9 region..."
				with open(regionFile, 'r') as file:
					for line in file:

						try:
							line=line.strip()
							if 'point' not in line:
								continue
							if ";" in line:
									coord=line.split("#")[0].split(";")[0]
									ra, dec=line.split("#")[0].split(";")[1].replace("point(", "").replace(")", "").split(",")
									color = line.split()[8]
									name=line.split("{")[-1].replace("}", "")
									if coord!="J2000":
										print "pyapp.fitstopng: region support is experimental, only J2000 ra-dec is implemented."
										fig.save(outfile)
										return
							else:
								ra, dec=line.split("#")[0].replace("point(", "").replace(")", "").split(",")
								name=line.split("{")[-1].replace("}", "")					
								xmin, xmax, ymin, ymax=0., 360., -90., 90.      #temporary hack for different format of region files

							# Make sure the coordinates are floats
							ra = float(ra)
							dec = float(dec)

							if 'magenta' in color:
								color = 'none'
								freeSource = False
							elif 'green' in color:
								color = 'black'
								freeSource = True

							# Only plot sources that are within the image area
							if (float(ra)>xmin) and (float(ra)<xmax) and (float(dec)>ymin) and (float(dec)<ymax):

								# Only label the sources that were left free in the likelihood fit
								if freeSource == True:
									print "adding source", name, " at (ra=%f, dec=%f) deg" % (ra, dec) 
									fig.show_markers(ra, dec, edgecolor=color, facecolor=color, marker='x', alpha=0.5, s=20, linewidths=1.5, clip_on=True)
									fig.add_label(ra, dec-1, name, color=color, clip_on=True, alpha=0.5, size=9)

						except:

							# Skip this line
							pass


				# Save the file
				fig.save(modelMapPlot_annotated)
				fig.close()
				print "\nModel map image saved to", modelMapPlot_annotated


		except Exception, message:
			print message
			print traceback.format_exc()
			
	# Convert the high resolution counts map to a png			
	if makeCountsMap == True:

		if os.path.isfile(cmap_HighResolution):

			print '\nCreating a high resolution counts map...'

			ds9cool = {'red': lambda v : 2 * v - 1,'green': lambda v : 2 * v - 0.5,'blue': lambda v : 2 * v}
			register_cmap('ds9cool', data=ds9cool)

			fig = aplpy.FITSFigure(cmap_HighResolution)
			fig.show_colorscale(cmap = "ds9cool", stretch='linear')
			fig.image.autoscale()

			fig.add_label(0.5, 1.025, sourceName, relative=True, size='large')

			fig.add_colorbar()
			fig.colorbar.set_location('right')
			fig.colorbar.set_width(0.2)  
			fig.colorbar.set_pad(0.05) 
			fig.add_grid()
			fig.grid.set_alpha(0.25)
			fig.axis_labels.set_font(size='large', weight='medium', stretch='normal', family='sans-serif', style='normal', variant='normal')

			fig.tick_labels.show()
			fig.tick_labels.show_x()
			fig.tick_labels.show_y()
			fig.tick_labels.set_xformat('ddd:dd')
			fig.tick_labels.set_yformat('ddd:dd')

			ra_center, dec_center = fig.pixel2world(250, 250)
			fig.recenter(ra_center, dec_center, radius=13)

			cmap_HighResolution_png = cmap_HighResolution.replace('.fits', '.png')
			print 'Saving %s' % cmap_HighResolution_png
			fig.save(cmap_HighResolution_png)

		else:

			print "\nError: could not find cmap file: %s" % cmap_HighResolution
			print "Continuing... "

	# Clean up
	print "\nCleaning up..."

	# Remove any dumped cores
	cores = glob.glob('core.*')

	if len(cores) > 0:
		cmd = "rm %s/core.*" % OutputDirectory
		os.system(cmd)	

	# Delete the pfiles directory
	if(os.path.isdir(PFILESDirectory)==True):
		cmd = "rm -R %s" % PFILESDirectory
		os.system(cmd)


	# # Copy over a select number of results if this is a repository job
	# if repositoryJob == True:

	# 	print "\nMoving repository results from scratch disk..."

	# 	# Define the list of results to be saved
	# 	items_to_copy = [modelMap, modelMapPlot_annotated, likelihoodFitPlot, xmlModel, cmap_HighResolution_png]

	# 	# Create the results directory if it doesn't already exist
	# 	if os.path.isdir(OutputDirectory_NonScratch) is False:
	# 		print "\nCreating output directory:\n%s\n" % OutputDirectory_NonScratch
	# 		command = "mkdir -p %s" % OutputDirectory_NonScratch
	# 		os.system(command)

	# 	if os.path.isdir(OutputDirectory_NonScratch):
	# 		for item in items_to_copy:
	# 			filename = item.split('/')[-1]
	# 			filename_NSF = "%s/%s" % (OutputDirectory_NonScratch, filename)
	# 			print "mv %s %s" % (item, filename_NSF)
	# 			os.system("mv %s %s" % (item, filename_NSF))

	# Delete all files except those 
	if nuke == True:

		print '\n** Nuclear option initiated! **'
		shutil.rmtree(OutputDirectory, ignore_errors=True)
		# try:
		# 	print "rmdir %s" % OutputDirectory
		# 	os.system("rmdir %s" % OutputDirectory)
		# except Exception, message:
		# 	print message
		# 	print traceback.format_exc()

	# Delete all files in the results directory except for the likelihood fit results
	elif cleanupAll == True:

		# Create a list of files to exclude from the deletion
		excludeList = [likelihoodResults]		

		# Delete all other files in the OutputDirectory
		files = glob.glob("%s/*" % OutputDirectory)
		for file in files:
			if file not in excludeList:
				print "rm %s" % file
				os.system("rm %s" % file)

		print "Done."

	# Delete working files
	elif cleanup == True:

		# files_to_delete = [ft1file, ft2file, expmap, expmapFlat, bexpmap, bexpmap_allSky, ltcube, ccube, cmap, cmap_HighResolution, srcmap, modelMap, xmlModel_withoutCandidateSource, filteredEventsMKT, filteredEvents]
		files_to_delete = [ft1file, ft2file, expmap, expmapFlat, bexpmap, bexpmap_allSky, ltcube, ccube, cmap, srcmap, xmlModel_withoutCandidateSource, filteredEventsMKT, filteredEvents]

		for file in files_to_delete:
			if os.path.isfile(file): 
				print "Deleting %s" % file
				os.remove(file)

		print "\nDone."

	# Move things back from the scratch directory if this is a batch job
	if job_id != None and nuke != True:

		print "\nMoving results from scratch disk..."
		if os.path.isdir(OutputDirectory_NonScratch):
			print "mv %s/* %s" % (OutputDirectory, OutputDirectory_NonScratch)
			os.system("mv %s/* %s" % (OutputDirectory, OutputDirectory_NonScratch))
		else:
			print "mv %s %s" % (OutputDirectory, OutputDirectory_NonScratch)
			os.system("mv %s %s" % (OutputDirectory, OutputDirectory_NonScratch))

		# Delete the scratch space directory
		if os.path.isdir(OutputDirectory):
			cmd = "rm -R %s/*" % OutputDirectory
			print cmd
			os.system(cmd)	

	# Update the repository database
	if repositoryJob == True and performLikelihoodFit == True:

		if 'like' in locals(): 

			print "\nUpdating database..."

			try:

				results = {}

				# results['return_code'] = returnCode
				# results['irfs'] = irfs
				# results['ROI'] = ROI
				# results['zmax'] = zmax
				# results['fixed_model'] = fixedModel
				# results['fix_index'] = fixIndex
				# results['adaptive_index'] = adaptiveIndex
				# results['remove_weak_sources'] = removeWeakSources

				# Make sure that negative zero doesn't get entered into the db
				if ts_fixedIndex == 0:
					ts_fixedIndex = 0
				if ts_freeIndex == 0:
					ts_freeIndex = 0

				# Fixed index values
				if ts_fixedIndex is not None:
					results['ts'] = "%.2f" % ts_fixedIndex

				if returnCode_fixedIndex is not None:
					results['return_code'] = returnCode_fixedIndex

				if photonIndex_fixedIndex is not None:
					results['photon_index'] = "%.2f" % photonIndex_fixedIndex
					results['photon_index_error'] = "%.2f" % photonIndexError_fixedIndex

				if photonFlux_fixedIndex is not None:
					results['photon_flux'] = "%.2e" % photonFlux_fixedIndex
					results['photon_flux_error'] = "%.2e" % photonFluxError_fixedIndex
				
				if energyFlux_fixedIndex is not None:
					results['energy_flux'] = "%.2e" % energyFlux_fixedIndex
					results['energy_flux_error'] = "%.2e" % energyFluxError_fixedIndex

				if photonFluxUpperLimit95 is not None:
					results['photon_flux_upper_limit'] = "%.2e" % photonFluxUpperLimit95

				if energyFluxUpperLimit95 is not None:
					results['energy_flux_upper_limit'] = "%.2e" % energyFluxUpperLimit95

				if galacticNormalization_fixedIndex is not None:
					results['GAL'] = "%.2f" % galacticNormalization_fixedIndex

				if isotropicNormalization_fixedIndex is not None:
					results['EG'] = "%.2f" % isotropicNormalization_fixedIndex


				# Free index values
				if ts_freeIndex is not None:
					results['ts2'] = "%.2f" % ts_freeIndex

				if returnCode_freeIndex is not None:
					results['return_code2'] = returnCode_freeIndex

				if photonIndex_freeIndex is not None:
					results['photon_index2'] = "%.2f" % photonIndex_freeIndex
					results['photon_index_error2'] = "%.2f" % photonIndexError_freeIndex

				if photonFlux_freeIndex is not None:
					results['photon_flux2'] = "%.2e" % photonFlux_freeIndex
					results['photon_flux_error2'] = "%.2e" % photonFluxError_freeIndex
				
				if energyFlux_freeIndex is not None:
					results['energy_flux2'] = "%.2e" % energyFlux_freeIndex
					results['energy_flux_error2'] = "%.2e" % energyFluxError_freeIndex

				if galacticNormalization_freeIndex is not None:
					results['GAL2'] = "%.2f" % galacticNormalization_freeIndex

				if isotropicNormalization_freeIndex is not None:
					results['EG2'] = "%.2f" % isotropicNormalization_freeIndex


				if fit_tolerance is not None:
					results['fit_tolerance'] = fit_tolerance

				if logL_fixedIndex is not None and logL_freeIndex is not None:
					results['dlogl'] = "%.2e" % (logL_fixedIndex - logL_freeIndex)


				DatabaseTools.registerJobCompletion(source_name, cadence, bin_id, job_id, results=results, job_status='DONE', comment='SUCCESS', verbose=True)

			except Exception, message:
				print message
				print traceback.format_exc()

				DatabaseTools.registerJobCompletion(source_name, cadence, bin_id, job_id, comment=message, job_status='FAIL', verbose=True)

		else:
			print "Skipping database update. No likelihood results."

	print '\n\nAnalysis Complete.\n'


	systemTime = subprocess.check_output('date', shell=True)
	# print "Timestamp - All Done at: \n%s" % systemTime
	print "\n%s" % systemTime


	return


##########################################################################################

def tsmap(sourceName, ra, dec, tmin, tmax, dra=7, ddec=7, binsize=0.15, emin=100, emax=1e5, tsMin=25, irfs='P8R3_SOURCE_V2', association='none', getData=True, \
	generateFiles=True, performLikelihoodFit=False, makeSourceMap=False, cleanup=True, justGetData=False, statistic='UNBINNED', skipDiffuseResponse=False):

	sourceAnalysis(sourceName, ra, dec, tmin, tmax, dra=dra, ddec=ddec, binsize=binsize, emin=emin, emax=emax, tsMin=tsMin, irfs=irfs, association=association, getData=getData, generateFiles=generateFiles, performLikelihoodFit=False, makeSourceMap=False, maketsmap=True, makeSummaryMap=False, makeModelMap=False, cleanup=True, cleanupAll=False, nuke=False, justGetData=False, fixedModel=True, statistic='UNBINNED', skipDiffuseResponse=False)


##########################################################################################

def dtsmap(sourceName, ra, dec, tmin, tmax, dra=7, ddec=7, binsize=0.15, emin=100, emax=1e5, action='both', tsMin=25, association='none', irfs='P8R3_SOURCE_V2', \
	getData=True, generateFiles=True, performLikelihoodFit=True, nuke=True, fixedModel=True, statistic='UNBINNED', verbose=False, test=False, maxJobs=10000, batch=True, \
	interpolation='nearest', resubmit=True, plotMaps=True, pickleResults=False, removeWeakSources=False, ROI=None, maxValue=None, useEnergyUL=False, fileExtension='png'):

	# Define the home directory
	# LikelihoodDirectory = '/sdf/group/kipac/u/kocevski/Data3/Likelihood'

	# Define the script directory
	# ScriptDirectory = LikelihoodDirectory + '/Scripts'

	# Define the results directory
	# ResultsDirectory = "%s/Results" % (LikelihoodDirectory)

	# Check if the user has write access to this location.  If not, create a subdirectory in the currnet working directory
	if os.access(ResultsDirectory, os.W_OK) == False:
		# Set the output directory to the working directory
		OutputDirectory = os.getcwd() + '/%s' % sourceName
	else:
		# Set the output directory within the likelihood directory 
		OutputDirectory = "%s/%s" % (ResultsDirectory, sourceName)


	# Define the log directory
	LogDirectory = OutputDirectory + '/dtsmap'
	JobsDirectory = OutputDirectory + '/dtsmap'

	# Define the default region file
	# if region == None:
	# 	region = LikelihoodDirectory + '/Catalogs/gll_psc_v16.reg'

	# Generate the output file names
	tsMapFigure = OutputDirectory + '/dTSmap_%s.%s' % (sourceName, fileExtension)
	ulMapFigure = OutputDirectory + '/dULmap_%s.%s' % (sourceName, fileExtension)
	tsMapPickle = OutputDirectory + '/dTSmap_%s.pickle' % sourceName
	ulMapPickle = OutputDirectory + '/dULmap_%s.pickle' % sourceName
	upperLimitResultsFile = OutputDirectory + '/dULResults_%s.txt' % sourceName

	# Create the output directory if necessary
	if 'submit' in action or 'both' in action:

		print "\nCreating custom output directory:\n%s" % OutputDirectory        
		cmd = "mkdir -p " + OutputDirectory
		os.system(cmd)

		# Create the output directory
		print "\nCreating log/job directory:\n%s" % LogDirectory        
		cmd = "mkdir -p " + LogDirectory
		os.system(cmd)

	# Convert everything to a float
	ra = float(ra)
	dec = float(dec)
	dra = float(dra)
	ddec = float(ddec)
	binsize = float(binsize)

	# Calculate the pixel scale
	xsize = int( dra / (binsize) )
	ysize = int( ddec / (binsize) )

	print "\nCreating custom fits header."

	# Create the wcs string
	headerString = """
	NAXIS   =                    2
	NAXIS1  =                   %s
	NAXIS2  =                   %s
	CTYPE1  = 'RA---AIT'
	CRPIX1  =                   %s
	CRVAL1  =                   %s
	CDELT1  =                   %s
	CUNIT1  = 'deg     '
	CTYPE2  = 'DEC--AIT'          
	CRPIX2  =                   %s
	CRVAL2  =                   %s
	CDELT2  =                   %s
	CUNIT2  = 'deg     '
	CROTA2  =                    0
	""" % (xsize, ysize, (xsize+1)/2.0, ra, -1*binsize, (ysize+1)/2.0, dec, binsize)

	# Create a fits header using the wcs string
	target_header = fits.Header.fromstring(headerString, sep='\n')

	# Create the wcs object from the fits header
	wcs = WCS(target_header)

	# Loop through all combinations of Ra and Dec and submit a job for each one
	RaDecPairs = {}
	binNumbers = []
	binNumber = 0

	# Loop through each x, y pair
	for x in range(xsize):
		for y in range(ysize):

			# Get the ra and dec for given pixel
			raStep = wcs.all_pix2world(x,y,0)[0].item()
			decStep = wcs.all_pix2world(x,y,0)[1].item()

			# Record the coordinate pair for the bin number
			RaDecPairs[binNumber] = [raStep, decStep]

			# Increment the bin number
			binNumber = binNumber + 1

	# Calculate the corner coordinates
	raDec_lowerLeft = wcs.all_pix2world(0,0,0)
	raDec_upperLeft = wcs.all_pix2world(0,ysize-1,0)
	raDec_lowerRight = wcs.all_pix2world(xsize-1,0,0)
	raDec_upperRight = wcs.all_pix2world(xsize-1,ysize-1,0)

	# Display the coordinate grid information
	print "\nTS map grid size: %s x %s" % (xsize, ysize)
	print "Bin size: %s deg" % binsize
	print " "
	print "(%.2f, %.2f)   (%.2f, %.2f)" % (raDec_upperLeft[0].item(), raDec_upperLeft[1].item(), raDec_upperRight[0].item(), raDec_upperRight[1].item())
	print " -----------------------------"
	print " |                           |"
	print " |                           |"
	print " |                           |"
	print " |                           |" 
	if len(str("%.2f" % float(ra))) == 6:
		if len(str("%.2f" % float(dec))) == 4:
			print " |      (%.2f, %.2f)       |" % (float(ra), float(dec))
		else:
			print " |      (%.2f, %.2f)     |" % (float(ra), float(dec))
	elif len(str("%.2f" % float(ra))) == 5:
		if len(str("%.2f" % float(dec))) == 4:
			print " |      (%.2f, %.2f)       |" % (float(ra), float(dec))
		else:		
			print " |      (%.2f, %.2f)       |" % (float(ra), float(dec))
	else:
		if len(str("%.2f" % float(dec))) == 4:
			print " |      (%.2f, %.2f)       |" % (float(ra), float(dec))
		else:		
			print " |      (%.2f, %.2f)       |" % (float(ra), float(dec))			
	print " |             x             |"
	print " |                           |"
	print " |                           |"
	print " |                           |"
	print " |                           |"					
	print " -----------------------------"
	print "(%.2f, %.2f)    (%.2f, %.2f)" % (raDec_lowerLeft[0].item(), raDec_lowerLeft[1].item(), raDec_lowerRight[0].item(), raDec_lowerRight[1].item())

	# Warn the user that they haven't specified an action
	if action == None:
		print "\nError: No action specified.\n\nOptions include:\n'submit' - Submit jobs to the batch farm\n'collect' - Collect the results from submitted jobs"
		return

	# Submit the jobs
	if 'submit' in action or 'both' in action:

		# Print the total number of jobs
		print "\nSubmitting a total of %s Jobs\n" % (xsize * ysize)

		# Keep track of the jobs submitted. This allows the user to specify how many jobs should be running at any given time.
		jobsInQueue = 0

		# Get the bin numbers
		binNumbers = RaDecPairs.keys()

		for binNumber in binNumbers:

			# Get the ra and dec step
			raStep = RaDecPairs[binNumber][0]
			decStep = RaDecPairs[binNumber][1]

			# Check to see if the number of jobs in the queue is greater than the max.  If so, wait for the jobs to leave the queue before submitting more.
			while jobsInQueue >= int(maxJobs):

				print "\nMaximum number of submitted jobs (%s) reached.  Waiting..." % maxJobs
				print "Total number of remaining jobs to submit: %s\n" % remainingJobs

				# Wait 60 seconds before polling the job statuses
				if test == False:
					time.sleep(60)

				# Get the number of jobs actively in the queue
				command = "bjobs -g %s | wc" % JobsDirectory	
				process = subprocess.Popen(command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, close_fds=True)
				lines = process.stdout.readlines()
				firstLine = lines[0]
				
				# Extract the number of jobs that are running
				try:				
					if 'No' in firstLine.split()[0]:
						jobsInQueue = 0
					else:
						jobsInQueue = int(firstLine.split()[0]) - 1
				except:
					pass


			# Setup the job
			logfile = LogDirectory + "/dtsmap_bin%s.log" % binNumber

			# Make the job name
			jobName = "dtsmap_b%s" % binNumber				

			# Generate a unique source name
			uniqueSourceName = '%s_b%s' % (sourceName, binNumber)

			# Construct the command		
			# command = """LikelihoodAnalysis.py %s %s %s %s %s irfs=%s fixedModel=%s nuke=%s removeWeakSources=%s fixIndex=%s""" % (uniqueSourceName, raStep, decStep, tmin, tmax, irfs, fixedModel, nuke, removeWeakSources, fixIndex)
			command = """LikelihoodAnalysis.py %s %s %s %s %s irfs=%s fixedModel=%s nuke=%s performFreeIndexFit=False""" % (uniqueSourceName, raStep, decStep, tmin, tmax, irfs, fixedModel, nuke)

			# Specify where to find the python script
			if ScriptDirectory != None:
				command = ScriptDirectory + "/" + command 

			# Construct the process call
			process = 'bsub -oo ' + logfile + ' -J ' + jobName + ' -W 180 -R rhel60 -g ' + JobsDirectory + ' "' + command + '"'
		
			# Display the command
			if verbose == True:
				print process
				print ""

			# Start the process
			if test == False:
				if batch == True:

					# Wait 2 seconds between job submissions
					# time.sleep(2)

					# Execute the command
					subprocess.call(process, shell=True)

				else:

					# Execture the command
					os.system(command)


			# Increment the bin number
			jobsInQueue = jobsInQueue + 1

			# Get the number of remaining jobs
			remainingJobs = ((xsize * ysize) - binNumber)


		print "\nTotal number of jobs submitted: %s" % binNumber
		print "All jobs submitted.\n"


		# Check to see if the number of jobs in the queue is greater than the max.  If so, wait for the jobs to leave the queue before submitting more.
		if 'both' in action:

			print ""
			waitTime = 0
			while jobsInQueue > 0 or waitTime < 180:

				print "Remaining jobs: %s" % jobsInQueue

				# Wait 60 seconds before polling the job statuses
				if test == False:
					time.sleep(60)
					waitTime = waitTime + 1

					if waitTime >= 180:
						break					

				# Get the number of jobs actively in the queue
				command = "bjobs -g %s | wc" % JobsDirectory	
				process = subprocess.Popen(command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, close_fds=True)
				lines = process.stdout.readlines()
				firstLine = lines[0]
				
				# Extract the number of jobs that are running
				try:				
					if 'No' in firstLine.split()[0]:
						jobsInQueue = 0
						break

					else:
						jobsInQueue = int(firstLine.split()[0]) - 1
				except Exception, message:
					print message
					print 'Waiting...'

	if 'collect' in action or 'both' in action:

		print '\nCollecting results...'

		failedJobs = 0
		binNumbersRead = []
		TSs = []
		photonFluxUpperLimits = []

		# Create dictionaries to store the results
		LikelihoodResults = {}
		UpperLimitResults = {}

		numberOfReturnCode102 = 0
		numberOfReturnCode0 = 0
		numberOfReturnCode1 = 0
		numberOfReturnCode2 = 0

		print '\nReading logs from:\n%s\n' % LogDirectory

		# Get the bin numbers
		binNumbers = RaDecPairs.keys()

		# Calculate the total number
		totalNumberOfBins = xsize * ysize

		# Loop through each bin numbers
		for binNumber in binNumbers:

			# print binNumber, float(binNumber), int(float(binNumber)), totalNumberOfBins, int(float(binNumber))/totalNumberOfBins

			sys.stdout.write('\r')
			sys.stdout.write("Progress: %d%%" % ( ( float(binNumber) / float(totalNumberOfBins) ) * 100 ) )
			sys.stdout.flush()

			# Get the ra and dec step for each bin number
			raStep = RaDecPairs[binNumber][0]
			decStep = RaDecPairs[binNumber][1]

			# Generate a unique source name
			uniqueSourceName = '%s_b%s' % (sourceName, binNumber)

			# Define the log file
			logfile = "%s/dtsmap_bin%s.log" % (LogDirectory, binNumber)

			# Set default values
			ts = numpy.nan
			photonFluxUpperLimit = numpy.nan

			# parse the log file in search of the results
			if os.path.isfile(logfile):
				# print logfile

				# Loop through each line in the file
				for line in fileinput.input([logfile]):

					# Catch and resubmit failed likelihood fits
					if 'Return Code: 102' in line:

						failedJobs = failedJobs + 1
						numberOfReturnCode102 = numberOfReturnCode102 + 1

					if 'Return Code: 0' in line:
						numberOfReturnCode0 = numberOfReturnCode0 + 1

					if 'Return Code: 1' in line and 'Return Code: 102' not in line:
						numberOfReturnCode1 = numberOfReturnCode1 + 1

					if 'Return Code: 2' in line:
						numberOfReturnCode2 = numberOfReturnCode2 + 1

					# Extract the TS value
					# Extract the TS value
					if 'TS:' in line or 'TS (Fixed Index):' in line:
						LineContents = line.split()	

						if 'TS:' in line:
							ts = float(LineContents[1])
						else:
							ts = float(LineContents[3])

						# Make sure we don't have negative values
						if ts < 0: ts = 0

					# Extract the photon flux upper limit
					if 'Photon Flux Upper Limit:' in line:
						LineContents = line.split()	
						photonFluxUpperLimit = LineContents[4]

					# Extract the photon flux upper limit
					if 'Energy Flux Upper Limit (index=-2.1): ' in line:
						LineContents = line.split()	
						energyFluxUpperLimit = LineContents[5]

			else:
				
				print '\nfile not found: %s' % logfile
				failedJobs = failedJobs + 1

			# Store the ts and photon flux values
			# binNumbersRead.append(binNumber)
			# TSs.append(ts)
			# photonFluxUpperLimits.append(photonFluxUpperLimit)

			LikelihoodResults[binNumber] = ts

			if useEnergyUL == True:
				UpperLimitResults[binNumber] = energyFluxUpperLimit
			else:
				UpperLimitResults[binNumber] = photonFluxUpperLimit


		print "\nDone."

		print "\nNumber of return code 0: %s" % numberOfReturnCode0
		print "Number of return code 1: %s" % numberOfReturnCode1
		print "Number of return code 2: %s" % numberOfReturnCode2
		print "Number of return code 102: %s\n" % numberOfReturnCode102

		# print len(binNumbersRead)
		# print len(TSs)

		# Put the results in a dictionary for easy retrieval later
		# LikelihoodResults = {key:value for key, value in zip(binNumbersRead,TSs)}
		# UpperLimitResults = {key:value for key, value in zip(binNumbersRead,photonFluxUpperLimits)}

		# Make a matrix to store the ts values.  Saving any missing values as NaNs
		TSMap = numpy.zeros(shape=(xsize, ysize))
		UpperLimitMap = numpy.zeros(shape=(xsize, ysize))

		binNumber = 0
		xStep = 0
		yStep = 0
		badBinFound = False

		for x in range(xsize):
			for y in range(ysize):
	
				if binNumber in LikelihoodResults:

					if numpy.isnan(LikelihoodResults[binNumber]):
						badBinFound = True

					else:

						badBinFound = False
						TSMap[x][y] = LikelihoodResults[binNumber]
						UpperLimitMap[x][y] = UpperLimitResults[binNumber]			
						pass

				else:

					badBinFound = True

				if badBinFound == True:

					print "\nBin not found: %s" % binNumber
					print "%s/dtsmap_bin%s.log" % (LogDirectory, binNumber)
					TSMap[x][y] = numpy.nan
					UpperLimitMap[x][y] = numpy.nan		

					if resubmit == True:

						# Get the ra and dec step
						raStep = RaDecPairs[binNumber][0]
						decStep = RaDecPairs[binNumber][1]

						# Define the log file
						logfile = "%s/dtsmap_bin%s.log" % (LogDirectory, binNumber)

						# Construct the command		
						command = """LikelihoodAnalysis.py %s %s %s %s %s irfs=%s fixedModel=%s nuke=%s makePhotonProbs=False makePhotonMap=False plotFit=False performFreeIndexFit=False""" % (uniqueSourceName, raStep, decStep, tmin, tmax, irfs, fixedModel, nuke)

						# Specify where to find the python script
						if ScriptDirectory != None:
							command = ScriptDirectory + "/" + command 

						# Make the job name
						jobName = "dtsmap_b%s" % binNumber	

						# Construct the process call
						process = 'bsub -oo ' + logfile + ' -J ' + jobName + ' -W 2880 -R rhel60 -g ' + JobsDirectory + ' "' + command + '"'
					
						# Display the command
						if verbose == True:
							print process

						# Start the process
						if test == False:
							if batch == True:
								print process
								subprocess.call(process, shell=True)
							else:
								print command
								os.system(command)


				# if TSMap[x][y] < -1:
				# 	print "Bin with TS < -1: %s" % binNumber
				# 	print "%s/dtsmap_bin%s.log" % (LogDirectory, binNumber)					
				# 	TSMap[x][y] = numpy.nan
				# 	UpperLimitMap[x][y] = numpy.nan										
				# 	pass

				binNumber = binNumber + 1
				pass

			pass


		# Finding the maximum TS
		MaxTS = numpy.nanmax(TSMap)
		
		# Check to see if a maximum couldn't be found.
		if numpy.isnan(MaxTS) == True:
			print "\nAnalysis Complete."
			print "Maximum TS: %s" % 'None'
			print "Coordinates: RA = %s, Dec = %s" % ('NA', 'NA')
			print "*** Unable to locate maximum TS ***"

		else:

			# Find the location of the maximum TS
			MaxBin = numpy.nanargmax(TSMap)
			MaxRa = RaDecPairs[MaxBin][0]
			MaxDec = RaDecPairs[MaxBin][1]


		# Rotate and flip the TS map matrix in order to it to match ra and dec ordering conventions
		TSMap = numpy.rot90(TSMap)
		TSMap = numpy.flipud(TSMap)
		# TSMap = numpy.fliplr(TSMap)

		# Rotate and flip the upper limit matrix in order to it to match ra and dec ordering conventions
		UpperLimitMap = numpy.rot90(UpperLimitMap)
		UpperLimitMap = numpy.flipud(UpperLimitMap)
		# UpperLimitMap = numpy.fliplr(UpperLimitMap)

		# Calculate the media upper limit within the ROI
		if ROI != None:

			# Save the upper limits results
			output = open(upperLimitResultsFile, 'w')
			output.write("%s Median Upper Limit Results:\n" % sourceName)

			print "\nMedian Upper Limits:"

			# Convert float values to a list
			if type(ROI) is not list:
				ROI = [ROI]

			# Loop throuh each ROI size and calculate the median upper limit
			for radius in ROI:

				# Start a list to contain all of the upper limits within the specified ROI
				upperlimits = []

				# Loop through each ra dec pair and calculate the angular seperation from the center of the dtsmap
				for binNumber in RaDecPairs.keys():

					# Get the coordinates
					ra_bin = RaDecPairs[binNumber][0]
					dec_bin = RaDecPairs[binNumber][1]

					# Get the angular seperation
					distance = angularSeperation(ra, dec, ra_bin, dec_bin)

					# Record the upper limit if it's within the ROI
					if distance <= radius:
						upperlimits.append( UpperLimitResults[binNumber] )

				# Turn the upper limits list into a numpy array
				upperlimits = numpy.array(upperlimits)
				upperlimits = upperlimits.astype(float)

				# Print the results
				if useEnergyUL == True:
					print 'ROI < %s deg: %s MeV cm-2 s-1' % (radius, numpy.median(upperlimits))
					output.write('ROI < %s deg: %s MeV cm-2 s-1\n' % (radius, numpy.median(upperlimits)) )
				else:
					print 'ROI < %s deg: %s photons cm-2 s-1' % (radius, numpy.median(upperlimits))
					output.write('ROI < %s deg: %s photons cm-2 s-1\n' % (radius, numpy.median(upperlimits)) )

			# Close the file
			output.close()
			print '\nSaving median upper limits results to: %s\n' % upperLimitResultsFile

		# Plot the results
		if plotMaps == True:

			# Plot the ts map
			print '\nCreating ts map image...'
			plotImage(TSMap, wcs, filename=tsMapFigure, colorbarLabel='TS', ROI=ROI, stretchColorValue=25, maxValue=maxValue)

			# Plot the upper limit map
			print 'Creating upper limits map image...'
			# plotImage(UpperLimitMap, wcs, filename=ulMapFigure, region=None, colorbarLabel=r'log Photon Flux UL (95%) (ph cm$^{-2}$ s$^{-1}$)', ROI=ROI, stretchColorValue=3e-7, maxValue=maxValue)
			if useEnergyUL == True:
				plotImage(UpperLimitMap, wcs, filename=ulMapFigure, colorbarLabel=r'log Energy Flux UL (95%) (MeV cm$^{-2}$ s$^{-1}$)', colorbarScientificNotation=True, ROI=ROI, maxValue=maxValue)
			else:
				plotImage(UpperLimitMap, wcs, filename=ulMapFigure, colorbarLabel=r'log Photon Flux UL (95%) (ph cm$^{-2}$ s$^{-1}$)', colorbarScientificNotation=True, ROI=ROI, maxValue=maxValue)


		# Pickle the results
		if pickleResults == True:
			print "\nPickling results..."
			print 'Saving ts map results to: %s' % tsMapPickle
			pickle.dump( TSMap, open( tsMapPickle, "wb" ) )
			print 'Saving upper limit map results to: %s\n' % ulMapPickle		
			pickle.dump( UpperLimitMap, open( ulMapPickle, "wb" ) )


		return TSMap, UpperLimitMap


##########################################################################################

def dtsmap_ligo(sourceName, tmin, tmax, RAs=None, Decs=None, emin=100, emax=1e5, zmax=105, action=None, tsMin=25, association='none', irfs='P8R3_SOURCE_V2', getData=True, generateFiles=True, \
	performLikelihoodFit=True, nuke=True, fixedModel=True, statistic='UNBINNED', verbose=False, test=False, maxJobs=500, batch=True, interpolation='nearest', resubmit=True, plotMaps=True, \
	pickleResults=False, region=None, removeWeakSources=False, ROI=None, maxTSValue=None, useEnergyUL=False, useAlternativeTS=False, ligoSkymap=None, nside=64, plotTS=True, \
	plotUL=True, updateDB=False):

	if RAs == None and Decs == None and ligoSkymap == None:
		print "Please specify a LIGO sky map or an array of RAs and Decs. Exiting..."
		return

	# Get the RA and Dec if the user supplied a skymap 
	if ligoSkymap != None:

		try:
			import LIGOTools
		except:
			print "Unable to load LIGOTools.py. Exiting..."
			return

		# Set the default healpix binning
		if nside == None:
			nside = 128

		RAs, Decs = LIGOTools.getPixelCoordinates(ligoSkymap, nside=nside, showPlot=False, pickleResults=False)

	# Define the script directory
	ScriptDirectory = LikelihoodDirectory + '/Scripts'

	# Check if the user has write access to this location.  If not, create a subdirectory in the currnet working directory
	if os.access(ResultsDirectory, os.W_OK) == False:
		# Set the output directory to the working directory
		OutputDirectory = os.getcwd() + '/%s' % sourceName
	else:
		# Set the output directory within the likelihood directory 
		OutputDirectory = "%s/%s" % (ResultsDirectory, sourceName)


	# Define the log directory
	LogDirectory = OutputDirectory + '/dtsmap'
	JobsDirectory = OutputDirectory + '/dtsmap'

	# Define the default region file
	# if region == None:
	# 	region = LikelihoodDirectory + '/Catalogs/gll_psc_v16.reg'

	# Generate the output file names
	RaDecPairsPickle = OutputDirectory + '/RaDecPairs_%s_%s_%s.pickle' % (sourceName, tmin, tmax)
	LikelihoodResultsPickle = OutputDirectory + '/dtsmapResults_%s_%s_%s.pickle' % (sourceName, tmin, tmax)
	UpperLimitResultsPickle = OutputDirectory + '/ulmapResults_%s_%s_%s.pickle' % (sourceName, tmin, tmax)

	# Create the output directory if necessary
	if 'submit' in action or 'both' in action:

		print "\nCreating custom output directory:\n%s" % OutputDirectory        
		cmd = "mkdir -p " + OutputDirectory
		os.system(cmd)

		# Check to see if any previous results exists, and back them up if they do
		if os.path.isdir(LogDirectory) == True:

			print "\nPrevious log directory found. Backing up contents..."

			# Get the number of previous backup directories
			previous_log_directories = glob.glob(LogDirectory + '_v*')
			number_of_backup_directories = len(previous_log_directories)

			# Define the backup directory name and move the existing directory there
			LogDirectory_backup = LogDirectory + '_v%s' % number_of_backup_directories
			print "mv %s %s" % (LogDirectory, LogDirectory_backup)
			shutil.move(LogDirectory, LogDirectory_backup)


		# Create the output directory
		print "\nCreating log/job directory:\n%s" % LogDirectory        
		cmd = "mkdir -p " + LogDirectory
		os.system(cmd)

	# Calculate the pixel sasecale
	xsize = len(RAs)
	ysize = len(Decs)

	# Loop through all combinations of Ra and Dec and submit a job for each one
	RaDecPairs = {}
	binNumber = 0

	# Loop through each x, y pair
	for raStep, decStep in zip(RAs, Decs):

		# Record the coordinate pair for the bin number
		RaDecPairs[binNumber] = [raStep, decStep]

		# Increment the bin number
		binNumber = binNumber + 1


	# Submit the jobs
	if 'submit' in action or 'both' in action:

		if updateDB == True:
			DatabaseToolsLIGO.updateDatabase(sourceName, 'analysisStatus', 'Launching Jobs')
			DatabaseToolsLIGO.exportJSON()

		# Print the total number of jobs
		print "\nSubmitting a total of %s Jobs\n" % (xsize)

		# Keep track of the  number of active jobs. This allows the user to specify how many jobs should be running at any given time.
		numberOfActiveJobs = 0

		# Create a list to store all of the JobIDs
		submittedJobIDs = []

		# Get the bin numbers
		binNumbers = RaDecPairs.keys()

		if test == True:
			maxJobs = 1e6;

		for binNumber in binNumbers:

			# Get the ra and dec step
			raStep = RaDecPairs[binNumber][0]
			decStep = RaDecPairs[binNumber][1]

			# Check to see if the number of jobs in the queue is greater than the max.  If so, wait for the jobs to leave the queue before submitting more.
			while numberOfActiveJobs >= int(maxJobs):

				print "\nMaximum number of submitted jobs (%s) reached.  Waiting..." % maxJobs
				print "Total number of remaining jobs to submit: %s" % remainingJobs

				# Wait 60 seconds before polling the job statuses
				if test == False:
					time.sleep(60)

					# Get the number of jobs actively in the queue
					numberOfActiveJobs = slurm.getNumberOfActiveJobs(comment=sourceName)

			# Setup the job
			logfile = LogDirectory + "/dtsmap_bin%s.log" % binNumber

			# Make the job name
			jobName = "dtsmap_b%s" % binNumber				

			# Generate a unique source name
			uniqueSourceName = '%s_b%s' % (sourceName, binNumber)

			# Construct the command		
			# command = """LikelihoodAnalysis.py %s %s %s %s %s irfs=%s fixedModel=%s nuke=%s removeWeakSources=%s fixIndex=%s zmax=%s""" % (uniqueSourceName, raStep, decStep, tmin, tmax, irfs, fixedModel, nuke, removeWeakSources, fixIndex, zmax)
			command = """LikelihoodAnalysis.py %s %s %s %s %s irfs=%s nuke=%s zmax=%s makePhotonProbs=False makePhotonMap=False plotFit=False performFreeIndexFit=False""" % (uniqueSourceName, raStep, decStep, tmin, tmax, irfs, nuke, zmax)

			# Specify where to find the python script
			if ScriptDirectory != None:
				command = ScriptDirectory + "/" + command 

			# Construct the process call
			# process = 'bsub -oo ' + logfile + ' -J ' + jobName + ' -W 60 -R "select[!deft && rhel60]" -g ' + JobsDirectory + ' "' + command + '"'
		
			# Display the command
			if verbose == True:
				print command

			# Start the process
			if test == False:

				# Wait 2 seconds between job submissions
				# time.sleep(0.5r)

				# Execute the command
				# subprocess.call(process, shell=True)

				# Execute the command
				job_id = slurm.sbatch(command, logfile=logfile, comment=sourceName, jobName=jobName, verbose=True, test=test) 

				# Sore the job ID
				submittedJobIDs.append(job_id)

			# Increment the number of active jobs
			numberOfActiveJobs = numberOfActiveJobs + 1

			# Get the number of remaining jobs
			remainingJobs = (xsize - binNumber)

		totalNumberOfJobsSubmitted = binNumber

		print "\nAll jobs submitted.\n"
		print "Total number of jobs submitted: %s" % totalNumberOfJobsSubmitted

		# print "\nSubmitted job IDs:"
		# print submittedJobIDs
	
		systemTime = subprocess.check_output('date', shell=True)
		print "\n%s" % systemTime

		if 'both' in action:

			print "\nWaiting for the remaining jobs to finish..."

			# Check to see if the number of jobs in the queue is greater than the max.  If so, wait for the jobs to leave the queue before submitting more.
			waitTime = 0
			while numberOfActiveJobs > 0 or waitTime < 120:

				# Wait 60 seconds before polling the job statuses
				if test == False:
					time.sleep(60)
					waitTime = waitTime + 1

					if waitTime >= 120:
						break

				else:

					numberOfActiveJobs = 0

				# Get the number of jobs actively in the queue
				numberOfActiveJobs = slurm.getNumberOfActiveJobs(comment=sourceName)

				print "\nJobs remaining: %s" % numberOfActiveJobs

				if numberOfActiveJobs == 0:
					break


				# Extract the number of jobs that are running
				# try:
				# 	if 'No' in firstLine.split()[0]:
				# 		jobsInQueue = 0
				# 		break

				# 	else:
				# 		jobsInQueue = int(firstLine.split()[0]) - 1

				# 		percentComplete = ( (totalNumberOfJobsSubmitted-jobsInQueue) / float(totalNumberOfJobsSubmitted) ) * 100.0
				# 		if percentComplete < 0:
				# 			percentComplete = 0

				# 		if updateDB == True:
				# 			updateDatabase(database_lvem, sourceName, 'analysisStatus', '%.2f%%' % percentComplete)

				# except Exception, message:
				# 	print message
				# 	print 'Waiting...'


			print "\nAll jobs done."

			systemTime = subprocess.check_output('date', shell=True)
			print "\n%s" % systemTime

	if 'collect' in action or 'both' in action:

		print '\nCollecting results...'

		failedJobs = 0
		binNumbersRead = []
		TSs = []
		photonFluxUpperLimits = []

		# Create dictionaries to store the results
		LikelihoodResults = []
		UpperLimitResults = []

		numberOfReturnCode102 = 0
		numberOfReturnCode0 = 0
		numberOfReturnCode1 = 0
		numberOfReturnCode2 = 0

		print '\nReading logs from:\n%s\n' % LogDirectory

		# Get the bin numbers
		binNumbers = RaDecPairs.keys()

		# Calculate the total number
		totalNumberOfBins = xsize

		# Loop through each bin numbers
		for binNumber in binNumbers:

			# print binNumber, float(binNumber), int(float(binNumber)), totalNumberOfBins, int(float(binNumber))/totalNumberOfBins

			sys.stdout.write('\r')
			sys.stdout.write("Progress: %d%%" % ( ( float(binNumber) / float(totalNumberOfBins) ) * 100 ) )
			sys.stdout.flush()

			# Get the ra and dec step for each bin number
			raStep = RaDecPairs[binNumber][0]
			decStep = RaDecPairs[binNumber][1]

			# Generate a unique source name
			uniqueSourceName = '%s_b%s' % (sourceName, binNumber)

			# Define the log file
			logfile = "%s/dtsmap_bin%s.log" % (LogDirectory, binNumber)

			# Set default values
			ts = numpy.nan
			photonFluxUpperLimit = numpy.nan
			energyFluxUpperLimit = numpy.nan

			# parse the log file in search of the results
			if test == True:

				ts = numpy.random.random()
				photonFluxUpperLimit = numpy.random.random() * 1e-4
				energyFluxUpperLimit = numpy.random.random() * 1e-6

				numberOfReturnCode0 = numpy.nan
				numberOfReturnCode1 = numpy.nan
				numberOfReturnCode2 = numpy.nan
				numberOfReturnCode102 = numpy.nan

			elif os.path.isfile(logfile):
				# print logfile

				# Loop through each line in the file
				for line in fileinput.input([logfile]):

					# Catch and resubmit failed likelihood fits
					if 'Return Code: 102' in line:

						failedJobs = failedJobs + 1
						numberOfReturnCode102 = numberOfReturnCode102 + 1

					if 'Return Code: 0' in line:
						numberOfReturnCode0 = numberOfReturnCode0 + 1

					if 'Return Code: 1' in line and 'Return Code: 102' not in line:
						numberOfReturnCode1 = numberOfReturnCode1 + 1

					if 'Return Code: 2' in line:
						numberOfReturnCode2 = numberOfReturnCode2 + 1

					# Extract the TS value
					if 'CandidateSource: ' in line:
						LineContents = line.split()	
						ts_includingAllSources = float(LineContents[1])	

					# Extract the TS value
					if 'TS:' in line or 'TS (Fixed Index):' in line:
						LineContents = line.split()	

						if 'TS:' in line:
							ts = float(LineContents[1])
						else:
							ts = float(LineContents[3])

						# Make sure we don't have negative values
						if ts < 0: 
							ts = 0

						# Make sure we don't have any extreme values
						if ts > 1e20:
							ts = ts_includingAllSources	

					# Extract the photon flux upper limit
					if 'Photon Flux Upper Limit:' in line:
						LineContents = line.split()	
						photonFluxUpperLimit = float(LineContents[4])

						# Exclude negative values
						if photonFluxUpperLimit < 0:
							photonFluxUpperLimit = numpy.nan

					# Extract the photon flux upper limit
					if 'Energy Flux Upper Limit:' in line:
						LineContents = line.split()	
						if 'MeV cm-2 s-1' in line:
							# Convert from MeV to ergs
							energyFluxUpperLimit = float(LineContents[4]) * 1.60218e-6
						else:
							energyFluxUpperLimit = float(LineContents[4])

						# Exclude negative values
						if energyFluxUpperLimit < 0:
							energyFluxUpperLimit = numpy.nan

				if useAlternativeTS == True:
					ts = ts_includingAllSources

			else:
				
				print '\nfile not found: %s' % logfile
				failedJobs = failedJobs + 1

			# Store the ts and photon flux values
			# binNumbersRead.append(binNumber)
			# TSs.append(ts)
			# photonFluxUpperLimits.append(photonFluxUpperLimit)

			LikelihoodResults.append(ts)

			if useEnergyUL == True:
				UpperLimitResults.append(energyFluxUpperLimit)
			else:
				UpperLimitResults.append(photonFluxUpperLimit)


		print "\nDone."

		print "\nNumber of return code 0: %s" % numberOfReturnCode0
		print "Number of return code 1: %s" % numberOfReturnCode1
		print "Number of return code 2: %s" % numberOfReturnCode2
		print "Number of return code 102: %s\n" % numberOfReturnCode102

		if test == True:
			print "Test mode initiated!"
			print "Returning fake data...\n"

		if plotTS == True or plotUL == True:

			try:
				# sys.path.append("/sdf/group/kipac/u/kocevski/Data3/LATBA/lib/python_rhel6-64/")
				# sys.path.append("/sdf/group/kipac/u/kocevski/Data3/LATBA/bin/")
				from mpl_toolkits.basemap import Basemap

				if plotTS == True:
					LIGOTools.plotTSMap(ligoSkymap, LikelihoodResults, nside=nside, save=True, dataType='N%s_TS' % nside, maxValue=maxTSValue)

				if plotUL == True:
					LIGOTools.plotTSMap(ligoSkymap, UpperLimitResults, nside=nside, save=True, dataType='N%s_UL' % nside)

			except:
				print "Unable to load Basemap module. Skipping plots.\n"


		# Update the analysis status
		if updateDB == True:
			DatabaseToolsLIGO.updateDatabase(sourceName, 'analysisStatus', '%s%%' % '100')
			DatabaseToolsLIGO.exportJSON()


		# Pickle the results
		if pickleResults == True:
			print "\nPickling results..."
			print 'Saving likelihood results to: %s' % RaDecPairsPickle
			pickle.dump( RaDecPairs, open( RaDecPairsPickle, "wb" ) )			
			print 'Saving likelihood results to: %s' % LikelihoodResultsPickle
			pickle.dump( LikelihoodResults, open( LikelihoodResultsPickle, "wb" ) )
			print 'Saving upper limit results to: %s\n' % UpperLimitResultsPickle		
			pickle.dump( UpperLimitResults, open( UpperLimitResultsPickle, "wb" ) )		


		return RaDecPairs, numpy.array(LikelihoodResults), numpy.array(UpperLimitResults)


##########################################################################################

def LIGOAnalysis(ligoSkymap, dt=10000, sourceName=None, emin=100, emax=1e5, zmax=105, action='both', tsMin=9, association='none', irfs='P8R3_SOURCE_V2', getData=True, \
	generateFiles=True, performLikelihoodFit=True, nuke=True, fixedModel=True, statistic='UNBINNED', verbose=False, test=False, maxJobs=10000, batch=True, \
	interpolation='nearest', resubmit=True, plotMaps=True, pickleResults=False, removeWeakSources=False, ROI=None, maxValue=None, \
	useEnergyUL=False, useAlternativeTS=False, nside=64, plotTS=False, plotUL=False, makeTSMap=True, searchRadius=12, launchTSMaps=True, updateDB=True,\
	email=None, maxNumberOfBins=10000, farEstimation=False, offset=0, forceRun=False, objectID=None, maxTSValue=None, mostLikely=None, maxWaitTime=43200):

	try:

		# Add the neccessary paths
		print "\nAppending python path:\n%s/Scripts/\n" % LIGODirectory
		sys.path.append(LIGODirectory + "/Scripts/")

		import LIGOTools
		#import Mailer
		import Report
		import FermiPosition
		import slurm

	except Exception, message:
		print message
		print "\nUnable to load LIGOTools.py. Exiting..."
		return

	if farEstimation == True:
		updateDB = False
		email = 'dankocevski@gmail.com'

	# Check to see if a job with this ID is already running
	#jobIDs = slurm.getListofActiveJobs(comment='LIGO')

	# command = "bjobs -g %s" % LIGODirectory	
	# process = subprocess.Popen(command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, close_fds=True)
	# lines = process.stdout.readlines()

	# if 'No unfinished job found' not in lines[0]:
	# 	print "LIGO analysis already running.  Exiting..."
	# 	return

	# Define the pfiles directory
	PFILESDirectory = '%s/pfiles' % LikelihoodDirectory

	# Set the pfiles directory
	setPfilesDirectory(PFILESDirectory, verbose=True)


	# Get the FT2 files
	print "\n\n==================== Extracting Source Information ===================="

	# Open the sky map
	if os.path.isfile(ligoSkymap):
		fits = astro_fits.open(ligoSkymap)
	else:
		print '\nError: Skymap not found: %s' % ligoSkymap
		DatabaseToolsLIGO.updateDatabase(sourceName, 'analysisStatus', '%s' % 'No Skymap')

		return

	# GBM Headers
	if 'ORIGIN' in fits[0].header.keys():
		header = fits[0].header

	# LIGO Headers
	elif 'ORIGIN' in fits[1].header.keys():
		header = fits[1].header

	# Default other headers
	else:
		header = fits[1].header


	# Extract the source information
	try:
		dateTime = header['DATE-OBS']
		UTC_Date = dateTime.split('T')[0]
		UTC_Time = dateTime.split('T')[1]

		year = UTC_Date.split('-')[0]	
		month = UTC_Date.split('-')[1]		
		day = UTC_Date.split('-')[2]

		hour = UTC_Time.split(':')[0]		
		minute = UTC_Time.split(':')[1]		
		second = UTC_Time.split(':')[2]		

		# print "Resolving MET:"
		# print "computeMET(%s, %s, %s, %s, %s, %s)" % (year, month, day, hour, minute, second)
		MET = computeMET(year, month, day, hour, minute, second)
		# print "MET = %s" % MET

		# Define the analysis interval. Offset = 0 by default
		tmin = MET - offset
		tmax = MET + dt - offset

		# Round the seconds to three decimals points
		UTC_Time = hour + ':' + minute + ':' + '%.3f' % float(second)

	except Exception, message:
		print message
		print traceback.format_exc()

		print '\nUnable to determine triger UTC. Exiting.'
		return

	try:
		julianDate = header['MJD-OBS']
	except:
		julianDate = 'NA'

	try:
		detectors = header['H1,L1']
	except:
		detectors = 'NA'

	try:
		DISTMEAN = '%.2f' % header['DISTMEAN']
	except:
		DISTMEAN = 'NA'

	try:
		DISTSTD = '%.2f' % header['DISTSTD']

	except:
		DISTSTD = 'NA'


	# Define an alternative source name based on the date
	dateName =  year[2:] + month + day

	# Get the object ID
	if objectID is None:
		try:
			objectID = header['OBJECT']
		except:
			if sourceName is None:
				objectID = dateName
			else:
				objectID = sourceName

	# Set the source name equal to the dateName
	if sourceName is None:
		sourceName = dateName

	# Append the starting MET if this is a FAR estimation run
	if farEstimation == True:
		sourceName = sourceName + '_%s' % int(tmin)


	print "\nSource Name:	%s" % sourceName
	print "GraceDB ID:	%s" % objectID	
	print "UTC Date:	%s" % UTC_Date
	print "UTD Time:	%s" % UTC_Time
	print "MET Start:	%s" % tmin
	print "MET Stop:	%s" % tmax
	print "Mean Distance:	%s" % DISTMEAN
	print "Distance STD:	%s\n" % DISTSTD

	# Extract the ligo sky map file sans suffix
	ligoSkymap_sanSuffix = ligoSkymap.split('/')[-1].replace('.fits','')

	# Define a directory to store the results
	outputDirectory = LIGODirectory + '/Results/' + sourceName
	
	# Define the FAR directory (only used for FAR estimation runs)
	farDirectory = LIGODirectory + '/FAR/Runs/' + sourceName

	# Monitored Directory
	monitoredDirectory = LIGODirectory + '/Queue/'

	# Add the source to the database
	if updateDB == True:

		results = {}
		results['objectID'] = sourceName
		results['distMean'] = DISTMEAN
		results['distSTD'] = DISTSTD
		results['dataAvailability'] = '0%'
		results['analysisStatus'] = 'Awaiting Data'
		results['instantaneousCoverage'] = 'NA'
		results['timeToFullCoverage'] = 'NA'
		results['NumberOfCandidates_TS16'] = 'NA'
		results['NumberOfCandidates_TS25'] = 'NA'

		# Update the database
		DatabaseToolsLIGO.updateDatabaseWithDictionary(sourceName, results)
		DatabaseToolsLIGO.exportJSON()

	# Create the directory
	if not os.path.exists(outputDirectory):
		print "\nCreating output directory:\n%s" % outputDirectory
		os.makedirs(outputDirectory)

	# Move into the output directory 
	os.chdir(outputDirectory)

	# # Move the ligo skymap to the output directory
	# print "\nMoving LIGO sky map:"
	# ligoSkymap_newLocation = outputDirectory + '/' + ligoSkymap.split('/')[-1]
	# shutil.move(ligoSkymap, ligoSkymap_newLocation)
	# print "mv %s %s" % (ligoSkymap, ligoSkymap_newLocation)
	# ligoSkymap = ligoSkymap_newLocation

	# print "\nMoving LIGO sky map image:"
	# ligoSkymapImage = ligoSkymap.replace('.fits.gz','.png') 
	# ligoSkymapImage_newLocation = outputDirectory + '/' + ligoSkymapImage.split('/')[-1]
	# shutil.move(ligoSkymapImage, ligoSkymapImage_newLocation)
	# print "mv %s %s" % (ligoSkymapImage, ligoSkymapImage_newLocation)
	# ligoSkymapImage = ligoSkymapImage_newLocation

	# Copy the ligo skymap to the output directory
	if farEstimation == True:
		ligoSkymap_new = outputDirectory + '/' + ligoSkymap.split('/')[-1]
		print "\nCopying LIGO sky map:"
		print "\ncp %s %s" % (ligoSkymap, ligoSkymap_new)
		shutil.copyfile(ligoSkymap, ligoSkymap_new)
		ligoSkymap = ligoSkymap_new

	# Get the FT2 files
	print "\n\n==================== Checking Data Availability ===================="	

	dataComplete = False
	percentComplete = 0
	totalWaitTime = 0

	while dataComplete == False:

		# Check to see how much data is available between the specified interval
		percentComplete, dataComplete, inSAA = checkDataAvailability(tmin, tmax)

		if updateDB == True:
			DatabaseToolsLIGO.updateDatabase(sourceName, 'dataAvailability', '%.2f%%' % percentComplete)
			DatabaseToolsLIGO.exportJSON()

		if forceRun == True:
			print "Force run enabled. Proceeding."
			break

		if dataComplete == False:
			print "\nWaiting for data... %.2f%%" % percentComplete
			time.sleep(60*5)

			if totalWaitTime > maxWaitTime:

				DatabaseToolsLIGO.updateDatabase(sourceName, 'dataAvailability', '%.2f%%' % percentComplete)
				DatabaseToolsLIGO.updateDatabase(sourceName, 'analysisStatus', 'No Data')
				DatabaseToolsLIGO.exportJSON()

				print "\nDone.\n"
				return

			else:
				totalWaitTime = totalWaitTime + (60*5)

		else:
			break


	# Get the FT2 files
	print "\n\n==================== Getting 1s FT2 File ===================="	
	FT2File_1s = getFT2(sourceName, tmin, tmax, resolution='1s', returnFilename=True, maxRandomWait=0)


	print "\n\n==================== Getting 30s FT2 File ===================="		
	FT2File_30s = getFT2(sourceName, tmin, tmax, resolution='30s', returnFilename=True, maxRandomWait=0)

	# Plot the spacecraft navigation 
	print "\n\n==================== Plotting LAT Navigation ====================\n"	
	# Create the output name
	# fermiPositionPlot = ligoSkymap.replace('.fits','') + '/' + objectID + '_FermiPosition.png'    
	fermiPositionPlot = '/'.join(ligoSkymap.split('/')[0:-1]) + '/' + sourceName + '_FermiPosition.png'

	# Generate the navigation plot
	FermiPosition.plot(tmin, ft2file=FT2File_1s, name=str(int(float(tmin))), filename=fermiPositionPlot, inSAA=inSAA)


	# Plot the LAT FOV
	print "\n\n==================== Plotting LAT FOV ====================\n"	
	LIGOTools.plotLATFOV(FT2File_1s, ligoSkymap, MET=tmin, save=True, showPlot=False)


	# Plot the cumulative coverage
	print "\n\n==================== Calculating Cumulative Coverge ===================="
	instantaneousCoverage, timeToFullCoverage, numberOfBins, integrationTime, timeOfEntry = LIGOTools.getLATCoverage(FT2File_30s, ligoSkymap, T0=tmin, nside=nside, showPlot=False, save=True)


	# Make sure we're not submitting too many jobs
	if numberOfBins > maxNumberOfBins:
		print "\n\n==================== Rebinning LIGO Skymap ===================="		
		print "\nNumber of bins exceeds %s. Reducing LIGO skymap resolution to:" % maxNumberOfBins
		print "NSIDE = %s" % (nside/2)
		nside = nside/2

		print "\nRecalculating cumulative coverge for nside = %s" % nside
		instantaneousCoverage, timeToFullCoverage, numberOfBins, integrationTime, timeOfEntry = LIGOTools.getLATCoverage(FT2File_30s, ligoSkymap, T0=tmin, nside=nside, showPlot=False, save=False)

		# Recalculate the number of bins using the lower resolution
		RAs, Decs = LIGOTools.getPixelCoordinates(ligoSkymap, nside=nside, confidenceLevel=0.9, pickleResults=False)

		# Get the new number of bin
		numberOfBins = len(RAs)
		print "Number of bins: %s" % numberOfBins


	# Add the instantaneousCoverage and the timeToFullCoverage results to the database
	if updateDB == True:
		if instantaneousCoverage == 0:
			DatabaseToolsLIGO.updateDatabase(sourceName, 'instantaneousCoverage', '0%')
			DatabaseToolsLIGO.exportJSON()

		else:
			DatabaseToolsLIGO.updateDatabase(sourceName, 'instantaneousCoverage', '%.2f%%' % (instantaneousCoverage*100) )
			DatabaseToolsLIGO.exportJSON()


		DatabaseToolsLIGO.updateDatabase(sourceName, 'timeToFullCoverage', '%.2f' % timeToFullCoverage)
		DatabaseToolsLIGO.updateDatabase(sourceName, 'nside', '%s' % nside)
		DatabaseToolsLIGO.exportJSON()


	# Plot the intagration time and time of first observation
	print "\n\n==================== Plotting Cumulative Integration and Time of Entry ===================="

	LIGOTools.plotTSMap(ligoSkymap, integrationTime, nside=nside, save=True, dataType='N%s_IntegrationTime' % nside)
	LIGOTools.plotTSMap(ligoSkymap, timeOfEntry, nside=nside, save=True, dataType='N%s_TimeOfEntry' % nside)

	# Issue an email alert to announce the launch
	print "\n\n==================== Sending Launch Alert ===================="

	# Check if the distributed TS maps should be produced
	if 'BNS' in mostLikely or 'NSBH' in mostLikely:
		makeTSMap = True
		sendNotification = True
	else:
		makeTSMap = False
		sendNotification = False
		print "\nBNS or NSBH not detected. Skipping distributed TS map generation.\n"


	# Create the dtsmap
	if makeTSMap == True:

		# Calculate the estimated time
		jobsPerMinute = 0.006	# Empirical rate
		estimatedTime = ( jobsPerMinute * float(numberOfBins) ) / 60.0	# Hours

		if email is not None and sendNotification is True:
			print "\nIssuing launch alert..."
			#Mailer.sendLaunchAlert(sourceName, UTC_Date, UTC_Time, tmin, tmax, DISTMEAN, DISTSTD, nside, numberOfBins, estimatedTime, recipient=email)
			Report.sendLaunchAlert(sourceName, UTC_Date, UTC_Time, tmin, tmax, DISTMEAN, DISTSTD, nside, numberOfBins, estimatedTime)


		print "\n\n==================== Creating dTS Map ====================\n"

		# Submit the jobs and exit
		if 'submit' in action:
			dtsmap_ligo(sourceName, tmin, tmax, zmax=zmax, ligoSkymap=ligoSkymap, action=action, nside=nside, updateDB=updateDB, pickleResults=True, maxTSValue=maxTSValue, test=test)
			return

		# Submit the jobs and wait for the results to be finished
		else:
			RaDecPairs, LikelihoodResults, UpperLimitResults = dtsmap_ligo(sourceName, tmin, tmax, zmax=zmax, ligoSkymap=ligoSkymap, action=action, nside=nside, updateDB=updateDB, pickleResults=True, maxTSValue=maxTSValue, test=test, useEnergyUL=True)

			# Remove any nan values
			UpperLimitResults = UpperLimitResults[numpy.isfinite(UpperLimitResults)]

			print "\n%s Upper Limits Analysis:" % sourceName
			print "Minimum upper limit: %.2e erg/cm^2/s" % numpy.min(UpperLimitResults)
			print "Maximum upper limit: %.2e erg/cm^2/s" % numpy.max(UpperLimitResults)
			print "Median upper limit: %.2e +/- %.2e erg/cm^2/s" % (numpy.median(UpperLimitResults), numpy.std(UpperLimitResults))

			# Define a file to contain the upper limits analysis
			upperLimitsReport = ligoSkymap.replace('.fits.gz','.UpperLimits.txt')
	
			# Write the upper limits data to file
			print '\nSaving upper limits analysis:\n%s' % upperLimitsReport

			output = open(upperLimitsReport, 'w')
			output.write("%s Upper Limits Analysis:" % sourceName)
			output.write("\nMinimum upper limit: %.2e erg/cm^2/s" % numpy.min(UpperLimitResults))
			output.write("\nMaximum upper limit: %.2e erg/cm^2/s" % numpy.max(UpperLimitResults))
			output.write("\nMedian upper limit: %.2e +/- %.2e erg/cm^2/s" % (numpy.median(UpperLimitResults), numpy.std(UpperLimitResults)))
			output.close()



		print "\n\n==================== Finding Sources ====================\n"

		RAs = numpy.array([])
		Decs = numpy.array([])
		for key in RaDecPairs.keys():
			RAs = numpy.append(RAs, RaDecPairs[key][0])
			Decs = numpy.append(Decs, RaDecPairs[key][1])

		# Set the minimum cluster size based on the healpix resolution 
		if nside == 64:
			clusterMemberCut = 1
		
		elif nside == 128:
			clusterMemberCut = 1

		else: 
			clusterMemberCut = 1


		# Search for clusters with TS values > 25
		print "\nSearching for Source with TS > %s and radius < %s..." % (25, searchRadius)				
		clusters_TS25 = findClusters(RAs, Decs, data=LikelihoodResults, dataMinimum=25, searchRadius=searchRadius, clusterMemberCut=clusterMemberCut)
		NumberOfCandidates_TS25 = len(clusters_TS25.keys())

		# Add the number of sources to the database
		if updateDB == True:
			DatabaseToolsLIGO.updateDatabase(sourceName, 'NumberOfCandidates_TS25', '%s' % NumberOfCandidates_TS25)
			DatabaseToolsLIGO.exportJSON()


		# Search for clusters with TS values > 16
		print "\nSearching for Source with TS > %s and radius < %s..." % (16, searchRadius)		
		clusters_TS16 = findClusters(RAs, Decs, data=LikelihoodResults, dataMinimum=16, searchRadius=searchRadius, clusterMemberCut=clusterMemberCut)
		NumberOfCandidates_TS16 = len(clusters_TS16.keys())

		# Add the number of sources to the database
		if updateDB == True:
			DatabaseToolsLIGO.updateDatabase(sourceName, 'NumberOfCandidates_TS16', '%s' % NumberOfCandidates_TS16)
			DatabaseToolsLIGO.exportJSON()


		# Search for clusters with TS values > 9
		print "\nSearching for Source with TS > %s and radius < %s..." % (9, searchRadius)		
		clusters_TS9 = findClusters(RAs, Decs, data=LikelihoodResults, dataMinimum=9, searchRadius=searchRadius, clusterMemberCut=clusterMemberCut)
		NumberOfCandidates_TS9 = len(clusters_TS9.keys())


		# Examine all sources detected with TS > 9 for the FAR work, but only TS > 16 otherwise
		if farEstimation == True or tsMin == 9:
			NumberOfCandidates = NumberOfCandidates_TS9
			clusters = clusters_TS9
		else:
			NumberOfCandidates = NumberOfCandidates_TS16
			clusters = clusters_TS16


		# Plot the cluster locations
		LIGOTools.plotClusters(ligoSkymap, clusters=clusters)


		# Create TS maps for each of the sources
		if launchTSMaps == True and NumberOfCandidates > 0:

			print "\n\n==================== Launching TS map jobs ====================\n"
			
			# Keep track of the number of jobs in the queue
			jobsInQueue = 0

			for key in clusters.keys():

				# Generate the source name
				candidateSource = sourceName + '_Source' + str(key)

				ra = clusters[key][0]
				dec = clusters[key][1]

				# Setup tsmap parameters
				dra = 10
				ddec = 10
				binsize = 0.15
				nuke = False
				cleanup = True
				# fixedModel = True
				# removeWeakSources = False
				# fixIndex = True

				# Construct the command		
				command = """LikelihoodAnalysis.py %s %s %s %s %s dra=%s ddec=%s binsize=%s irfs=%s fixedModel=%s nuke=%s cleanup=%s maketsmap=True makePhotonMap=False makePhotonProbs=False performLikelihoodFit=True performFreeIndexFit=False""" % (candidateSource, ra, dec, tmin, tmax, dra, ddec, binsize, irfs, fixedModel, nuke, cleanup)

				# Specify where to find the python script
				if ScriptDirectory != None:
					command = ScriptDirectory + "/" + command 

				# Define the location of the log file
				logfile = outputDirectory + "/" + candidateSource + '_tsmap.log'

				# Define a location to store job information
				JobsDirectory = outputDirectory

				# Define the job name
				jobName = 'tsmap_' + candidateSource

				# Construct the process call
				# process = 'bsub -oo ' + logfile + ' -J ' + jobName + ' -W 120 -R rhel60 -g ' + JobsDirectory + ' "' + command + '"'

				# Display the command
				print "%s\n" % command

				# Start the process
				if test == False:
					if batch == True:

						# Execute the command
						# subprocess.call(process, shell=True)

						# Execute the command
						job_id = slurm.sbatch(command, logfile=logfile, comment=sourceName, jobName=jobName, verbose=True, test=test) 

					else:

						# Execture the command
						os.system(command)

				jobsInQueue = jobsInQueue + 1

			print "\nAll jobs submitted."
			
			systemTime = subprocess.check_output('date', shell=True)
			print "\n%s" % systemTime

			print "\nWaiting for the remaining jobs to finish..."

			# Check to see if the number of jobs in the queue is greater than the max.  If so, wait for the jobs to leave the queue before submitting more.
			waitTime = 0
			while jobsInQueue > 0 or waitTime < 45:

				print "Jobs remaining: %s" % jobsInQueue

				# Wait 60 seconds before polling the job statuses
				if test == False:
					time.sleep(60)
					waitTime = waitTime + 1

				# else:

				# 	jobsInQueue = 0


				# Get the number of jobs actively in the queue
				jobsInQueue = slurm.getNumberOfActiveJobs(comment=sourceName)

				if jobsInQueue == 0:
					break


			print "\nAll jobs done."

			systemTime = subprocess.check_output('date', shell=True)
			print "\n%s" % systemTime

			# Move the ts maps into place
			print "\nConsolidating TS map and likelihood products...\n"		
			for key in clusters.keys():

				# Generate the source name
				candidateSource = sourceName + '_Source' + str(key)

				# Generate the tsmap filename
				# tsMapFilename_fits_original = ResultsDirectory + '/' + candidateSource + '/tsmap_%s_%s_%s.fits' % (int(tmin), int(tmax), candidateSource)			
				# tsMapFilename_fits_new = outputDirectory + '/tsmap_%s.fits' % candidateSource

				tsMapFilename_png_original = ResultsDirectory + '/' + candidateSource + '/tsmap_%s_%s_%s.png' % (int(tmin), int(tmax), candidateSource)				
				tsMapFilename_png_new = outputDirectory + '/tsmap_%s.png' % candidateSource

				# sourceProbs_original = ResultsDirectory + '/' + candidateSource + '/srcprobs_%s_%s_%s.fits' % (int(tmin), int(tmax), candidateSource)				
				# sourceProbs_new = outputDirectory + '/srcprobs_%s.fits' % candidateSource

				countsMap_original = ResultsDirectory + '/' + candidateSource + '/countsMap_%s_%s_%s.png' % (int(tmin), int(tmax), candidateSource)				
				countsMap_new = outputDirectory + '/countsMap_%s.png' % candidateSource

				sourceProbMap_original = ResultsDirectory + '/' + candidateSource + '/srcprobsMap_%s_%s_%s.png' % (int(tmin), int(tmax), candidateSource)				
				sourceProbMap_new = outputDirectory + '/srcprobsMap_%s.png' % candidateSource


				# # Move the tsmap fits file to the parent results directory
				# if os.path.isfile(tsMapFilename_fits_original) == True:
				# 	try:
				# 		print "Moving %s to %s" % (tsMapFilename_fits_original, tsMapFilename_fits_new)
				# 		os.rename(tsMapFilename_fits_original, tsMapFilename_fits_new)			
				# 	except Exception, message:
				# 		print message
				# 		print traceback.format_exc()

				# Move the tsmap png file
				if os.path.isfile(tsMapFilename_png_original) == True:
					try:
						print "Moving %s to %s" % (tsMapFilename_png_original, tsMapFilename_png_new)			
						shutil.move(tsMapFilename_png_original, tsMapFilename_png_new)
					except Exception, message:
						print message
						print traceback.format_exc()

				# # Move the gtsrcprob fits file
				# if os.path.isfile(sourceProbs_original) == True:
				# 	try:
				# 		print "Moving %s to %s" % (sourceProbs_original, sourceProbs_new)			
				# 		os.rename(sourceProbs_original, sourceProbs_new)
				# 	except Exception, message:
				# 		print message
				# 		print traceback.format_exc()

				# Move the counts map png file
				if os.path.isfile(countsMap_original) == True:
					try:
						print "Moving %s to %s" % (countsMap_original, countsMap_new)			
						shutil.move(countsMap_original, countsMap_new)
					except Exception, message:
						print message
						print traceback.format_exc()

				# Move the source probability map png file
				if os.path.isfile(sourceProbMap_original) == True:
					try:
						print "Moving %s to %s" % (sourceProbMap_original, sourceProbMap_new)			
						shutil.move(sourceProbMap_original, sourceProbMap_new)
					except Exception, message:
						print message
						print traceback.format_exc()


				# Cleaning up
				if LikelihoodDirectory in ResultsDirectory and '..' not in candidateSource:
					try:
						print "Deleting %s\n" % (ResultsDirectory + '/' + candidateSource)
						shutil.rmtree(ResultsDirectory + '/' + candidateSource)
					except Exception, message:
						print message
						print traceback.format_exc()

	else:

		NumberOfCandidates_TS16 = 'NA'
		NumberOfCandidates_TS25 = 'NA'


	# Update the database
	if updateDB == True:
		DatabaseToolsLIGO.updateDatabase(sourceName, 'analysisStatus', '%s' % '100%')
		DatabaseToolsLIGO.exportJSON()


	print "\n\n==================== Emailing Completion Alert ====================\n"

	# Issue an email alert to announce the analysis completion
	if email is not None and sendNotification is True:

		print "\nIssuing completion alert..."
		#Mailer.sendCompletionAlert(sourceName, UTC_Date, UTC_Time, tmin, tmax, DISTMEAN, DISTSTD, instantaneousCoverage, timeToFullCoverage, NumberOfCandidates_TS16, NumberOfCandidates_TS25, recipient=email)
		Report.sendCompletionAlert(sourceName, UTC_Date, UTC_Time, tmin, tmax, DISTMEAN, DISTSTD, instantaneousCoverage, timeToFullCoverage, NumberOfCandidates_TS16, NumberOfCandidates_TS25)

	else:
		print "\nSkipping completion alert."


	print "\n\n==================== Analysis Products ====================\n"

	print "\nAnalysis products for %s:" % sourceName
	print "LIGO sky map: %s" % ligoSkymap
	print "FT2 (1s): %s" % FT2File_1s
	print "FT2 (30s): %s" % FT2File_30s
	print "LAT Pointing: %s" % ligoSkymap.replace('.fits.gz','.FOV.png')				
	print "Cumulative coverage: %s" % ligoSkymap.replace('.fits.gz','.coverage.png')	
	print "LAT Integration Time Map: %s" % ligoSkymap.replace('.fits.gz','.N%s_IntegrationTimeMap.png' % nside)		

	if makeTSMap == True:
		print "LAT TS Map: %s" % ligoSkymap.replace('.fits.gz','.N%s_TSMap.png' % nside)		
		print "LAT UL Map: %s" % ligoSkymap.replace('.fits.gz','.N%s_ULMap.png' % nside)		


	# Move the results to the FAR directory
	if farEstimation == True:

		# Remove the copy of the sky map
		os.remove(ligoSkymap)

		# Move the results
		print "\nMoving results to the FAR directory..."
		print "mv %s %s" % (outputDirectory, farDirectory)
		shutil.move(outputDirectory, farDirectory)


	print "\nDone.\n"



##########################################################################################

def lightcurve(sourceName, ra, dec, tmin=None, tmax=None, dt=None, timebins=None, MET=None, emin=100, emax=1e5, zmax=90, ROI=12, tsMin=25, irfs='P8R3_SOURCE_V2', association='none', \
	action='both', getData=True, generateFiles=True, nuke=True, fixedModel=True, statistic='UNBINNED', optimizer='MINUIT', optimizerSecondPass='NEWMINUIT', verbose=True, test=False, maxJobs=500, \
	batch=True, resubmit=True, plotLC=True, pickleResults=False, removeWeakSources=False, logCenter=True, annotations=None, xlog=False, ylog=False, xmin=None, xmax=None, ymin=None, ymax=None, \
	plotTS=True, plotTSHistogram=False, triggerMET=None, plotFlux=False, useMJD=False, OutputDirectory=None, maxJobRuntime=120, minjobsInQueue=10, freeVariableSources=True, use4FGL=False, ylim=None, \
	makeModelMap=False, performFreeIndexFit=True, FailedBinNumbers=None, collectAnalysisType='Fixed', quantifyFitQuality=False):


	if tmin is None and tmax is None and timebins is None:
		print "Please specify tmin, tmax, and dt OR timebins. Exiting\n"
		return


	if timebins is not None and 'orbit' in timebins:
		# getFT2('GW170608_FAR', 515952081.489, 518666481.489, resolution='1s', extendedName=True)
		pass

	# Check if the user has write access to this location.  If not, create a subdirectory in the current working directory
	if os.access(ResultsDirectory, os.W_OK) == False and OutputDirectory is None:

		# Set the output directory to the working directory
		OutputDirectory = os.getcwd() + '/%s' % sourceName

	else:
	
		if OutputDirectory is None:
		
			# Set the output directory within the likelihood directory 
			OutputDirectory = "%s/%s" % (ResultsDirectory, sourceName)

			# Define the log and job directory
			LogDirectory = OutputDirectory + '/lightcurve'
			JobsDirectory = OutputDirectory + '/lightcurve'

		else:

			# Define the log and job directory
			LogDirectory = OutputDirectory
			JobsDirectory = OutputDirectory


	# Create the output directory if necessary
	if 'submit' in action or 'both' in action:

		print "\nCreating custom output directory:\n%s" % OutputDirectory        
		cmd = "mkdir -p " + OutputDirectory
		os.system(cmd)

		# Create the output directory
		print "\nCreating log/job directory:\n%s" % LogDirectory        
		cmd = "mkdir -p " + LogDirectory
		os.system(cmd)

	elif 'collect' in action:

		# Check to see if the directory actually exists
		if os.path.isdir(OutputDirectory) == False:
			print "\nDirectory not found:\n%s\n" % OutputDirectory
			print "Exiting."
			return

	# Make sure there isn't a space in the association name (the underscore will be removed in the __main__ function)
	if ' ' in association:
		association = association.replace(' ', '_')


	# Generate the output plot file names
	tsPlot = OutputDirectory + '/tsPlot_%s.png' % sourceName 
	photonFluxPlot = OutputDirectory + '/photonFluxPlot_%s.png' % sourceName 
	photonIndexPlot = OutputDirectory + '/photonIndexPlot_%s.png' % sourceName 
	tsPlot = OutputDirectory + '/TSPlot_%s.png' % sourceName 
	tsPlotHistogram = OutputDirectory + '/TSHistogramPlot_%s.png' % sourceName 
	lightcurveResultsFile = OutputDirectory + '/LightCurveResults_%s.txt' % sourceName
	fitQualityPlot = OutputDirectory + '/FitQuality_%s_%sIndex.png' % (sourceName, collectAnalysisType)

	# Generate the pickle filenames
	lightcurvePickle = OutputDirectory + '/LightCurveResults_%s.pickle' % sourceName


	# Create the tstart and tstop arrays
	if timebins is not None:

		# Use the user defined timebins
		tstarts = timebins[0]
		tstops = timebins[1]
		dt = numpy.array([])

	else:

		# Generate the temporal bins
		timebins = numpy.arange(tmin, tmax, dt)
		tstarts = timebins[0:-1]
		tstops = timebins[1:]

		# Convert dt into days if using MJD
		if useMJD == True:
			dt = dt / 86400.0

		dts = numpy.array([dt] * len(tstarts))


	# Loop through the timebins and submit a job for each one
	timebinPairs = {}
	binNumbers = []
	binNumber = 0
	binNumberSkipped = 0



	for tstart, tstop in zip(tstarts, tstops):
		# Record the coordinate pair for the given bin number for later use
		timebinPairs[binNumber] = [tstart, tstop]

		# Increment the bin number
		binNumber = binNumber + 1


	# Submit the jobs
	if 'submit' in action or 'both' in action:

		# Print the total number of jobs
		print "\nSubmitting a total of %s Jobs...\n" % len(tstarts)

		# Keep track of the jobs submitted. This allows the user to specify how many jobs should be running at any given time.
		jobsInQueue = 0

		# Get the bin numbers
		binNumbers = timebinPairs.keys()

		for binNumber in binNumbers:

			if FailedBinNumbers is not None:
				if str(binNumber) not in FailedBinNumbers:
					print "\nSkipping bin: %s" % binNumber
					binNumberSkipped = binNumberSkipped + 1
					continue

			# Get the ra and dec step
			tstart = timebinPairs[binNumber][0]
			tstop = timebinPairs[binNumber][1]

			# Check to see if the number of jobs in the queue is greater than the max.  If so, wait for the jobs to leave the queue before submitting more.
			while jobsInQueue >= int(maxJobs):

				print "Maximum number of submitted jobs (%s) reached.  Waiting..." % maxJobs
				print "Total number of remaining jobs to submit: %s\n" % remainingJobs

				# Wait 60 seconds before polling the job statuses
				if test == False:
					time.sleep(60)

				# Get the number of jobs actively in the queue
				command = "bjobs -g %s | wc" % JobsDirectory	
				process = subprocess.Popen(command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, close_fds=True)
				lines = process.stdout.readlines()
				firstLine = lines[0]
				
				# Extract the number of jobs that are running
				try:
					if 'No' in firstLine.split()[0]:
						jobsInQueue = 0
					else:
						jobsInQueue = int(firstLine.split()[0]) - 1
				
				except Exception, message:
					print message
					print 'Waiting...'

			# Setup the job
			logfile = LogDirectory + "/lc_bin%s.log" % binNumber

			# Make the job name
			jobName = "lc_b%s" % binNumber				

			# Generate a unique source name
			uniqueSourceName = '%s_b%s' % (sourceName, binNumber)

			# Construct the command		
			command = """LikelihoodAnalysis.py %s %s %s %s %s irfs=%s zmax=%s fixedModel=%s nuke=%s removeWeakSources=%s tsMin=%s ROI=%s association=%s freeVariableSources=%s makeModelMap=%s performFreeIndexFit=%s verbose=True""" % (uniqueSourceName, ra, dec, tstart, tstop, irfs, zmax, fixedModel, nuke, removeWeakSources, tsMin, ROI, association, freeVariableSources, makeModelMap, performFreeIndexFit)

			# Specify where to find the python script
			if ScriptDirectory != None:
				command = ScriptDirectory + "/" + command 

			# Construct the process call
			process = 'bsub -oo ' + logfile + ' -J ' + jobName + ' -W ' + str(maxJobRuntime) + ' -R rhel60 -g ' + JobsDirectory + ' "' + command + '"'
		
			# Display the command
			if verbose == True or test == True:
				print process
				print ""

			# Start the process
			if test == False:
				if batch == True:

					# Wait 2 seconds between job submissions
					# time.sleep(2)

					# Execute the command
					subprocess.call(process, shell=True)

				else:

					# Execture the command
					os.system(command)


			# Increment the bin number
			jobsInQueue = jobsInQueue + 1

			# Get the number of remaining jobs
			remainingJobs = (len(tstarts) - binNumber)

		totalNumberOfJobsSubmitted = binNumber + 1 - binNumberSkipped

		print "\nTotal number of jobs submitted: %s" % (totalNumberOfJobsSubmitted)
		print "All jobs submitted.\n"


		if 'both' in action:

			print "\nWaiting for the remaining jobs to finish..."

			# Check to see if the number of jobs in the queue is greater than the max.  If so, wait for the jobs to leave the queue before submitting more.
			while jobsInQueue > minjobsInQueue:

				print "Jobs remaining: %s" % jobsInQueue

				# Wait 60 seconds before polling the job statuses
				if test == False:
					time.sleep(60)

				else:

					jobsInQueue = 0

				# Get the number of jobs actively in the queue
				command = "bjobs -g %s | wc" % JobsDirectory	
				process = subprocess.Popen(command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, close_fds=True)
				lines = process.stdout.readlines()
				firstLine = lines[0]
				
				# Extract the number of jobs that are running
				try:
					if 'No' in lines[0].split()[0]:
						jobsInQueue = 0

					else:
						jobsInQueue = int(lines[0].split()[0]) - 1

						percentComplete = ( (totalNumberOfJobsSubmitted-jobsInQueue) / float(totalNumberOfJobsSubmitted) ) * 100.0
						if percentComplete < 0:
							percentComplete = 0

				except Exception, message:
					print message
					print 'Wait...'

			print "All jobs done."



	if 'collect' in action or 'both' in action:

		print '\nCollecting results...'

		binNumbersRead = []
		TSs = []
		photonFlux = []	
		photonFluxError = []					
		photonFluxUpperLimits = []

		# Create dictionaries to store the results
		timebinResults = []
		tsResults = []
		photonFluxUpperLimitResults = []
		energyFluxUpperLimitResults = []
		photonFluxResults = []
		photonFluxErrorResults = []
		energyFluxResults = []
		energyFluxErrorResults = []
		photonIndexResults = []
		photonIndexErrorResults = []
		returnCodeResults = []
		fitToleranceResults = []

		numberOfReturnCode102 = 0
		numberOfReturnCode0 = 0
		numberOfReturnCode1 = 0
		numberOfReturnCode2 = 0
		numberOfZeroCount = 0
		failedJobs = 0

		binIDs = []
		failedBins = []
		runtimeResults = []

		if 'Free' in collectAnalysisType:
			analysisType = '(Free Index)'
		else:
			analysisType = '(Fixed Index)'

		print '\nReading logs from:\n%s\n' % LogDirectory

		# Get the bin numbers
		binNumbers = timebinPairs.keys()

		# Calculate the total number
		totalNumberOfBins = len(tstarts)

		# Loop through each bin numbers
		for binNumber in binNumbers:

			# Display the progress
			sys.stdout.write('\r')
			sys.stdout.write("Progress: %d%%" % ( ( float(binNumber) / float(totalNumberOfBins) ) * 100 ) )
			sys.stdout.flush()

			# Get the ra and dec step for each bin number
			tstart = timebinPairs[binNumber][0]
			tstop = timebinPairs[binNumber][1]

			# Generate a unique source name
			uniqueSourceName = '%s_b%s' % (sourceName, binNumber)

			# Define the log file
			logfile = "%s/lc_bin%s.log" % (LogDirectory, binNumber)

			# Set default values
			ts = numpy.nan
			photonFlux = numpy.nan
			photonFluxError = numpy.nan
			energyFlux = numpy.nan
			energyFluxError = numpy.nan
			photonFluxUpperLimit = numpy.nan
			photonIndex = numpy.nan
			photonIndexError = numpy.nan
			energyFluxUpperLimit = numpy.nan
			runtime = numpy.nan
			returnCode = numpy.nan
			binID = binNumber
			fitTolerance = numpy.nan

			# parse the log file in search of the results
			if os.path.isfile(logfile):
				# print logfile

				fileNotFound = False
				found0 = False
				found1 = False
				found2 = False
				found102 = False
				zeroPhotonCount = False

				# Generate the grep command
				# command = "grep -e 'Return Code:' -e 'TS:' -e 'Photon Flux Upper Limit:' -e 'Energy Flux Upper Limit:' -e 'Photon Flux:' -e 'Energy Flux:' -e 'Photon Index_Alpha:' -e 'Photon Index:' -e 'No photons survived' %s" % logfile

				# process = subprocess.Popen(command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, close_fds=True)
				# lines = process.stdout.readlines()

				# Loop through each line in the file
				for line in fileinput.input([logfile]):
				# for line in lines:

					# Catch and resubmit failed likelihood fits
					if 'Return Code %s: 102' % analysisType in line:
						found102 = True
						returnCode = 102
						if found0 == True or found1 == True or found2 == True:
							found0 = False
							found1 = False
							found2 = False

					if 'Return Code %s: 0' % analysisType in line and 'Return Code %s: 102' % analysisType not in line:						
						found0 = True
						returnCode = 0
						if found102 == True or found1 == True or found2 == True:
							found102 = False
							found1 = False
							found2 = False

					if 'Return Code %s: 1' % analysisType in line and 'Return Code %s: 102' % analysisType not in line:
						found1 = True
						returnCode = 25
						if found0 == True or found102 == True or found2 == True:
							found0 = False
							found102 = False
							found2 = False

					if 'Return Code %s: 2' % analysisType in line and 'Return Code %s: 102' % analysisType not in line:	
						found2 = True
						returnCode = 50
						if found0 == True or found1 == True or found102 == True:
							found0 = False
							found1 = False
							found102 = False

					# Extract the TS value
					if 'TS %s:' % analysisType in line:
						LineContents = line.split()	
						ts = float(LineContents[3])

						# Make sure we don't have negative values
						if ts < 0: ts = 0

					# Extract the photon flux upper limit
					if 'Photon Flux Upper Limit %s:' % analysisType in line:
						LineContents = line.split()	
						photonFluxUpperLimit = float(LineContents[4])

					# Extract the photon flux upper limit
					if 'Energy Flux Upper Limit %s:' % analysisType in line:
						LineContents = line.split()	
						energyFluxUpperLimit = float(LineContents[4])

					# Extract the photon flux upper limit
					if 'Photon Flux %s:' % analysisType in line:
						LineContents = line.split()	
						photonFlux = float(LineContents[4])
						photonFluxError = float(LineContents[6])

					# Extract the photon flux upper limit
					if 'Energy Flux %s:' % analysisType in line:
						LineContents = line.split()	
						energyFlux = float(LineContents[4])
						energyFluxError = float(LineContents[6])

					# # Extract the photon flux upper limit
					# if 'Photon Index_Alpha:' in line:
					# 	LineContents = line.split()	
					# 	photonIndex = float(LineContents[2])
					# 	photonIndexError = float(LineContents[4])

					if 'Photon Index %s:' % analysisType in line:
						LineContents = line.split()	
						photonIndex = float(LineContents[4])
						photonIndexError = float(LineContents[6])

					if 'No photons survived' in line:
						zeroPhotonCount = True

					if 'Run time :'  in line:
						LineContents = line.split()	
						runtime = float(LineContents[3])

					# if 'Turnaround time :'  in line:
					# 	LineContents = line.split()	
					# 	runtime = LineContents.split()[3]


			else:
				print '\nfile not found: %s' % logfile
				fileNotFound = True

			# Store the results
			tsResults.append(ts)
			photonFluxResults.append(photonFlux)
			photonFluxErrorResults.append(photonFluxError)
			energyFluxResults.append(energyFlux)
			energyFluxErrorResults.append(energyFluxError)
			photonIndexResults.append(photonIndex)
			photonIndexErrorResults.append(photonIndexError)
			photonFluxUpperLimitResults.append(photonFluxUpperLimit)
			energyFluxUpperLimitResults.append(energyFluxUpperLimit)
			returnCodeResults.append(returnCode)
			binIDs.append(binID)

			runtimeResults.append(runtime)

			# Store the bin centers
			if logCenter == True:
				timebin_center = (tstart*tstop)**0.5 
			else:
				timebin_center = tstart + (tstart+tstop)*0.5

			timebinResults.append(timebin_center)

			# Record the return code
			if fileNotFound == True:
				failedJobs = failedJobs + 1
				failedBins.append(logfile)
			elif found0 == True:
				numberOfReturnCode0 = numberOfReturnCode0 + 1
			elif found1 == True:
				numberOfReturnCode1 = numberOfReturnCode1 + 1
			elif found2 == True:
				numberOfReturnCode2 = numberOfReturnCode2 + 1
			elif found102 == True:
				numberOfReturnCode102 = numberOfReturnCode102 + 1
			elif zeroPhotonCount ==  True:
				zeroPhotonCount = zeroPhotonCount + 1
			else:
				failedJobs = failedJobs + 1
				failedBins.append(logfile)


		fitSummary = {}
		fitSummary['ReturnCode0'] = numberOfReturnCode0
		fitSummary['ReturnCode1'] = numberOfReturnCode1
		fitSummary['ReturnCode2'] = numberOfReturnCode2
		fitSummary['ReturnCode102'] = numberOfReturnCode102
		fitSummary['NoPhotons'] = numberOfZeroCount
		fitSummary['FailedBins'] = failedJobs
		fitSummary['FailedBinNumbers'] = []

		if len(failedBins) > 0:
			for logfile in failedBins:
				fitSummary['FailedBinNumbers'].append(logfile.split('lc_bin')[1].replace('.log',''))

		# print "\n\nTS Results:"
		# print tsResults

		# Make sure everything is an array
		timebinResults = numpy.array(timebinResults)
		tsResults = numpy.array(tsResults)
		photonFluxResults = numpy.array(photonFluxResults)
		photonFluxErrorResults = numpy.array(photonFluxErrorResults)
		energyFluxResults = numpy.array(energyFluxResults)
		energyFluxErrorResults = numpy.array(energyFluxErrorResults)
		photonIndexResults = numpy.array(photonIndexResults)
		photonIndexErrorResults = numpy.array(photonIndexErrorResults)
		photonFluxUpperLimitResults = numpy.array(photonFluxUpperLimitResults)
		energyFluxUpperLimitResults = numpy.array(energyFluxUpperLimitResults)
		returnCodeResults = numpy.array(returnCodeResults)
		binIDs = numpy.array(binIDs)

		# Determine which timebins have detections 
		detections = numpy.where(tsResults >= tsMin)
		nondetections = numpy.where((tsResults < tsMin) & (numpy.isfinite(tsResults) == True))

		# Convert everything to a relative time if an MET is specified
		if MET is not None:
			timebinResults = timebinResults - MET

		# Convert everything to MJD
		elif useMJD == True:

			# Convert dt into days
			dt = dt / 86400.0

			MJDs = numpy.array([])
			tstarts = numpy.array([])
			tstops = numpy.array([])

			for timebin in timebinResults:
				MDJ = computeMJD(timebin)

				MJDs = numpy.append(MJDs, MDJ)
				tstarts = numpy.append(tstarts, MDJ)
				tstops = numpy.append(tstops, MDJ+dt)

			timebinResults = MJDs


		print "\nDone."

		print "\nReturn code summary:"
		print "Number of return code 0: %s" % numberOfReturnCode0
		print "Number of return code 1: %s" % numberOfReturnCode1
		print "Number of return code 2: %s" % numberOfReturnCode2
		print "Number of return code 102: %s" % numberOfReturnCode102
		print "Number of zero photon counts: %s" % numberOfZeroCount
		print "Number of failed jobs: %s\n" % failedJobs

		print "Median runtime: %.2f s +/- %.2f s" % (numpy.median(runtimeResults), numpy.std(runtimeResults))

		print "\nFailed jobs:"
		for log in failedBins:
			print log

		if verbose == True:
			print "\nLightcurve Results:"
			print 'TStart, TEnd, TS, photonFlux +/-, photonIndex +/-, UpperLimit'
			for tstart, tstop, ts, photonFlux, photonFluxError, photonIndex, photonIndexError, photonFluxUpperLimit in zip(tstarts, tstops, tsResults, photonFluxResults, photonFluxErrorResults, photonIndexResults, photonIndexErrorResults, photonFluxUpperLimitResults):
				print tstart, tstop, ts, photonFlux, photonFluxError, photonIndex, photonIndexError, photonFluxUpperLimit

		print "\nWriting results to file:"
		output = open(lightcurveResultsFile, 'w')
		for tstart, tstop, ts, photonFlux, photonFluxError, energyFlux, energyFluxError, photonIndex, photonIndexError, photonFluxUpperLimit in zip(tstarts, tstops, tsResults, photonFluxResults, photonFluxErrorResults, energyFluxResults, energyFluxErrorResults, photonIndexResults, photonIndexErrorResults, photonFluxUpperLimitResults):
			output.write("%s %s %s %s %s %s %s %s\n" % (tstart, tstop, ts, photonFlux, photonFluxError, photonIndex, photonIndexError, photonFluxUpperLimit))
		output.close()
		print lightcurveResultsFile

		# Calculate the Speakman Rank Coefficent between the flux significance and TS
		if quantifyFitQuality == True:

			try:
				fluxRatio = photonFluxResults/photonFluxErrorResults
				good = numpy.isfinite(fluxRatio)
				print "\nLight curve fit quality:"
				print "F/dF vs TS: ", scipy.stats.spearmanr(numpy.sqrt(tsResults[good]), fluxRatio[good])
				print ""
				# plot.scatter(numpy.sqrt(tsResults[good]), fluxRatio[good], color='#3e4d8b', edgecolor='none')
				plot.scatter(numpy.sqrt(tsResults[good]), fluxRatio[good], c=returnCodeResults[good], edgecolor='none', alpha=0.75)
				# plot.xlim(0,50) 
				# plot.ylim(0,25) 
				plot.xlim(left=0)
				plot.ylim(bottom=0) 
				plot.xlabel(r'$\sqrt{\rm TS}$')
				plot.ylabel(r'$\frac{\rm F}{\sigma_{\rm F}}$', rotation=0, fontsize=20)
				plot.savefig(fitQualityPlot, bbox_inches='tight')
				plot.close()
				print "Fit quality plot saved to:\n%s" % (fitQualityPlot)

			except Exception, message:
				print message
				print traceback.format_exc()	


		# Plot the results
		if plotLC == True and test == False:

			if '3FGL_' in association:
				association = association.replace('_', ' ')

			# Set some plot defaults
			plot.rc('font',**{'size':12,'weight':'medium'})
			plot.rcParams['xtick.major.width'] = 1.0
			plot.rcParams['xtick.minor.width'] = 1.0
			plot.rcParams['ytick.major.width'] = 1.0
			plot.rcParams['ytick.minor.width'] = 1.0
			plot.rcParams['xtick.major.size'] = 6
			plot.rcParams['xtick.minor.size'] = 3
			plot.rc('axes', linewidth=1.2)
			plot.rcParams['legend.fontsize'] = 14
			plot.rc('font', family='sans-serif') 
			plot.rc('font', serif='Helvetica') 	
			#plot.rcParams['figure.figsize'] = 9.50, 6.39
			# plot.rcParams['figure.figsize'] = 9, 5.75
			plot.rcParams['figure.figsize'] = 10, 6.39


			##################### TS ########################

			# plot.figure(figsize=(10, 6.39))
			# ax = plot.gca()
			
			# # Plot the ts values
			# plot.scatter(timebinResults, tsResults, marker='o', s=25, edgecolors='black', color='#3e4d8b', linewidths=0.5, label='TS')
			# plot.errorbar(timebinResults, tsResults, xerr=[dts/2., dts/2.], fmt='none', color='#3e4d8b', ecolor='#3e4d8b')

			# # Setup the labels
			# if MET is not None:
			# 	plot.xlabel('Time - %s (sec)' % MET)
			# else:
			# 	if useMJD == True:
			# 		plot.xlabel('Time (MJD)')
			# 	else:
			# 		plot.xlabel('Time (sec)')


			# plot.ylabel('TS')

			# # plot.legend((r'theta < 75', 'zenith < 90', 'ROI = 12'), frameon=False, scatterpoints=1, loc='upper left')
			# plot.annotate('P8R3_SOURCE_V2', xy=(0.825, 0.90), xytext=(0,0), xycoords='figure fraction', textcoords='offset points', fontsize=10, clip_on=False)
			# plot.annotate('ROI = ' + str(ROI) + u"\u00b0", xy=(0.825, 0.87), xytext=(0,0), xycoords='figure fraction', textcoords='offset points', fontsize=10, clip_on=False)
			# plot.annotate('Theta < 75' + u"\u00b0", xy=(0.825, 0.84), xytext=(0,0), xycoords='figure fraction', textcoords='offset points', fontsize=10, clip_on=False)
			# plot.annotate('Zenith < ' + str(zmax) + u"\u00b0", xy=(0.825, 0.81), xytext=(0,0), xycoords='figure fraction', textcoords='offset points', fontsize=10, clip_on=False)

			# # Setup the plot
			# if MET is not None:
			# 	tmax = tstops[-1] - MET
			# 	tmin = tstarts[0] - MET				
			# else:
			# 	tmax = tstops[-1]
			# 	tmin = tstarts[0]
			# duration = tmax-tmin

			# if ymin is not None and ymax is not None:
			# 	ax.set_ylim(ymin, ymax)

			# if xmin is not None and xmax is not None:
			# 	ax.set_xlim(xmin, xmax)
			# else:
			# 	ax.set_xlim(tmin, tmax)

			# # Get the current axis object
			# ax = plot.gca()

			# # Set the x-axis minor tick frequency
			# minorLocator = AutoMinorLocator()
			# ax.xaxis.set_minor_locator(minorLocator)

			# # Set the y-axis minor tick frequency
			# minorLocator = AutoMinorLocator()        
			# ax.yaxis.set_minor_locator(minorLocator)

			# # Set a minimum y value
			# ax.set_ylim(bottom=0)

			# # Annotate the MET of interest
			# if triggerMET != None:
			# 	plot.plot([triggerMET,triggerMET], [ax.get_ylim()[0],ax.get_ylim()[1]], linestyle='--', color='darkred')

			# # Set the plot title
			# ax.set_title(association, fontsize=12)

			# # Save the plot
			# print '\nSaving photon TS plot to:\n%s' % tsPlot
			# plot.savefig(tsPlot, bbox_inches='tight', dpi=96)
			# plot.close()


			##################### TS Histogram ########################

			# Create the TS histogram plot
			if plotTSHistogram == True:

				plot.figure(figsize=(10, 6.39))

				plot.hist(tsResults[numpy.isfinite(tsResults)], bins=50, color='#3e4d8b', edgecolor='#3e4d8b', alpha=1)
				plot.hist(tsResults[numpy.isfinite(tsResults)], bins=50, color='black', edgecolor='black', alpha=0.9, histtype='step')

				ax = plot.gca()
				ax.set_ylim(bottom=0.5)
				plot.yscale('log')

				plot.xlabel('TS')
				plot.ylabel('N')

				# Save the plot
				print '\nSaving photon TS histogram plot to:\n%s' % tsPlotHistogram
				plot.savefig(tsPlotHistogram, bbox_inches='tight', dpi=96)
				plot.close()


			##################### Photon Flux ########################

			# Create the photon flux figure
			# fig, ax = plot.subplots()
			fig = plot.figure(figsize=(12, 6.39))
			ax = plot.gca()

			try:

				xerrors = [(dt/2.)]*len(photonFluxResults[detections])

				# Plot the flux values
				# plot.errorbar(timebinResults[detections], photonFluxResults[detections], yerr=photonFluxErrorResults[detections], fmt='o', markersize=5, color='#3e4d8b', ecolor='#3e4d8b', markeredgecolor='black', label='Photon Flux')
				# plot.step(timebinResults[detections], photonFluxResults[detections], color='#3e4d8b')
				plot.scatter(timebinResults[detections], photonFluxResults[detections], marker='o', s=25, edgecolors='black', color='#3e4d8b', linewidths=0.5)

				# Plot the upper limits
				# plot.errorbar(timebinResults[nondetections], photonFluxUpperLimitResults[nondetections], yerr=photonFluxUpperLimitResults[nondetections]*0.1, uplims=numpy.ones(len(nondetections)), fmt='v', markersize=5, color='#3e4d8b', ecolor='#3e4d8b', markeredgecolor='black', label='Photon Flux Limits')
				plot.scatter(timebinResults[nondetections], photonFluxUpperLimitResults[nondetections], marker='v', s=25, edgecolors='black', color='#3e4d8b', linewidths=0.5, alpha=0.6)

				# Don't let the error bars affect the plot scale
				ax.set_autoscale_on(False)

				# Plot the error bars
				plot.errorbar(timebinResults[detections], photonFluxResults[detections], xerr=[dts[detections]/2., dts[detections]/2.], yerr=photonFluxErrorResults[detections], fmt='none', markersize=5, color='#3e4d8b', ecolor='#3e4d8b', markeredgecolor='black', label='Photon Flux', capsize=2, alpha=0.6)

				# plot.legend((r'theta < 75', 'zenith < 90', 'ROI = 12'), frameon=False, scatterpoints=1, loc='upper left')
				plot.annotate('P8R3_SOURCE_V2', xy=(0.825, 0.90), xytext=(0,0), xycoords='figure fraction', textcoords='offset points', fontsize=10, clip_on=False)
				plot.annotate('ROI = ' + str(ROI) + u"\u00b0", xy=(0.825, 0.87), xytext=(0,0), xycoords='figure fraction', textcoords='offset points', fontsize=10, clip_on=False)
				plot.annotate('Theta < 75' + u"\u00b0", xy=(0.825, 0.84), xytext=(0,0), xycoords='figure fraction', textcoords='offset points', fontsize=10, clip_on=False)
				plot.annotate('Zenith < ' + str(zmax) + u"\u00b0", xy=(0.825, 0.81), xytext=(0,0), xycoords='figure fraction', textcoords='offset points', fontsize=10, clip_on=False)

				# Setup the plot
				if MET is not None:
					tmax = tstops[-1] - MET
					tmin = tstarts[0] - MET				
				else:
					tmax = tstops[-1]
					tmin = tstarts[0]
				duration = tmax-tmin
				
				# Set the y-axis range
				if ylog == True:
					ymax=numpy.median(photonFluxResults[detections])*100
					ymin=numpy.median(photonFluxResults[detections])/100
					ax.set_ylim(ymin, ymax)
				elif ymin is None and ymax is None:
					ymax=numpy.median(photonFluxResults[detections])*10
					ymin=0
					ax.set_ylim(ymin, ymax)
				else:
					ax.set_ylim(ymin, ymax)

				# Set the x-axis range
				if xmin is not None and xmax is not None:
					ax.set_xlim(xmin, xmax)
				else:
					ax.set_xlim(tmin, tmax)

				# # Get the current axis object
				# ax = plot.gca()

				# Set the format of the y-axis to scientific notation
				ax.yaxis.set_major_formatter(mtick.FormatStrFormatter('%.1e'))

				# Set the x-axis minor tick frequency
				minorLocator = AutoMinorLocator()
				ax.xaxis.set_minor_locator(minorLocator)

				# Set the y-axis minor tick frequency
				minorLocator = AutoMinorLocator()        
				ax.yaxis.set_minor_locator(minorLocator)

				# Set a minimum y value
				if ylog == False:
					ax.set_ylim(bottom=0)
				else:
					if ylim is not None:
						ax.set_ylim(ylim)
					else:
						ax.set_ylim(bottom=numpy.median(photonFluxResults[detections]/100))

				# Annotate the MET of interest
				if triggerMET != None:
					plot.plot([triggerMET,triggerMET], [ax.get_ylim()[0],ax.get_ylim()[1]], linestyle='--', color='darkred')
					
				# Set a log scale
				if ylog == True:
					ax.set_yscale('log')

				if xlog == True:
					ax.set_xscale('log')

				# Set up the x-axis label
				if useMJD == True:
					plot.xlabel('Time (MJD)')
				else:
					plot.xlabel('Time (sec)')

				# Setup the y-axis label
				plot.ylabel(r'Photons cm$^{-2}$ s$^{-1}$')

				# Set the plot title
				ax.set_title(association, fontsize=12)

				# Save the plot
				print '\nSaving photon flux plot to:\n%s' % photonFluxPlot
				plot.savefig(photonFluxPlot, bbox_inches='tight', dpi=96)
				plot.close()

			except Exception, message:
				print message
				print traceback.format_exc()
				print "\nSkipping photon flux plot."



			##################### Photon Index ########################

			# Create the photon index figure
			fig, ax = plot.subplots()


			# Set up the x-axis label
			if useMJD == True:
				plot.xlabel('Time (MJD)')
			else:
				plot.xlabel('Time (sec)')

			# Setup the y-axis label
			plot.ylabel('Photon Index')

			# Plot the flux values
			plot.errorbar(timebinResults[detections], photonIndexResults[detections], xerr=[dts[detections]/2., dts[detections]/2.], yerr=photonIndexErrorResults[detections], fmt='o', color='#3e4d8b', ecolor='#3e4d8b', markeredgecolor='black', label='Photon Index')

			# Set the plot title

			ax.set_title(association, fontsize=12)

			# Save the plot
			print '\nSaving photon index plot to:\n%s' % photonIndexPlot
			plot.savefig(photonIndexPlot, bbox_inches='tight', dpi=96)
			plot.close()




		# Pickle the results
		if pickleResults == True:
			print "\nPickling results..."
			print 'Saving light curve results to: %s' % lightcurvePickle
			pickle.dump( [tstarts, tstops, tsResults, photonFluxResults, photonFluxErrorResults, photonIndexResults, photonIndexErrorResults, photonFluxUpperLimitResults], open( lightcurvePickle, "wb" ) )


		print "\nDone.\n"

		if pickleResults == False:

			results = {}

			results['timebin'] = timebinResults
			results['ts'] = tsResults
			results['photonFlux'] = photonFluxResults
			results['photonFluxError'] = photonFluxErrorResults
			results['photonFluxUpperLimit'] = photonFluxUpperLimitResults
			results['photonIndex'] = photonIndexResults
			results['photonIndexError'] = photonIndexErrorResults
			results['fitSummary'] = fitSummary
			results['returnCode'] = returnCodeResults
			results['binIDs'] = binIDs

			return results

		else:

			return

##########################################################################################

# def launchAGNJobs(sample, tstart, tstop, dt, verbose=True, test=False, checkExistingLogs=True, action='both', batch=True, maxJobs=3, cadence='3day', stageResults=False, maxJobRuntime=1440):

# 	tsMin = 9
# 	fixedModel = False
# 	fixIndex = True
# 	adaptiveIndex = True
# 	removeWeakSources = True

# 	# Define the working directories
# 	ProjectDirectory = '/sdf/group/kipac/u/kocevski/Data3/AGN'
# 	LogDirectory = '/sdf/group/kipac/u/kocevski/Data3/AGN'
# 	JobsDirectory = '/sdf/group/kipac/u/kocevski/Data3/AGN'

# 	if 'collect' in action:
# 		checkExistingLogs = False

# 	if 'collect' in action and batch == False:
# 		maxJobs = 200
# 		Results = {}
# 		resultsPickle = ProjectDirectory + '/Results_%sday.pickle' % (dt/86400)


# 	sourceNames, RA_hour, RA_min, RA_sec, Dec_deg, Dec_min, Dec_sec, fermiFluxes, telescopes, catalogNames = numpy.loadtxt(sample, dtype=str, unpack=True)
 
# 	# Keep track of the jobs submitted. This allows the user to specify how many jobs should be running at any given time.
# 	jobsInQueue = 0

# 	for sourceName, ra_hour, ra_min, ra_sec, dec_deg, dec_min, dec_sec, fermiFlux, telescope, catalogName in zip(sourceNames, RA_hour, RA_min, RA_sec, Dec_deg, Dec_min, Dec_sec, fermiFluxes, telescopes, catalogNames):

# 		if float(dec_deg) > 0:
# 			sign = 1
# 		else:
# 			sign = -1

# 		# print ra_hour, ra_min, ra_sec, (float(ra_hour) + (float(ra_min) + float(ra_sec)/60.)/60.) * (360/24.), dec_deg, dec_min, dec_sec, 

# 		ra = (float(ra_hour) + (float(ra_min) + float(ra_sec)/60.)/60.) * (360/24.)
# 		dec = sign * (abs(float(dec_deg)) + (float(dec_min) + float(dec_sec)/60.)/60.)

# 		# Setup the job
# 		logfile = LogDirectory + "/%s.log" % catalogName

# 		# Skip sources with existing logs
# 		if checkExistingLogs == True and os.path.isfile(logfile):
# 			print "\nSkipping %s. Log files exists:\n%s" % (sourceName, logfile)
# 			continue

# 		# Make the job name
# 		jobName = catalogName	

# 		# Generate a unique source name
# 		uniqueSourceName = catalogName

# 		# Create an association name
# 		association = catalogName.replace('3FGLJ','3FGL_J')

# 		# Construct the command		
# 		command = """LikelihoodAnalysis.py %s %s %s %s %s association=%s dt=%s tsMin=%s fixedModel=%s fixIndex=%s adaptiveIndex=%s removeWeakSources=%s makeLightcurve=True action=%s useMJD=True maxJobRuntime=%s""" % \
# 		(uniqueSourceName, ra, dec, tstart, tstop, association, dt, tsMin, fixedModel, fixIndex, adaptiveIndex, removeWeakSources, action, maxJobRuntime)

# 		# Specify where to find the python script
# 		if ScriptDirectory != None:
# 			command = ScriptDirectory + "/" + command 

# 		# Construct the process call
# 		process = 'bsub -oo ' + logfile + ' -J ' + jobName + ' -W 2880 -R rhel60 -g ' + JobsDirectory + ' "' + command + '"'

# 		print uniqueSourceName

# 		# Display the command
# 		if verbose == True or test == True:
# 			if batch == True:
# 				print process
# 			else:
# 				print command

# 		# Execute the command
# 		if test == False:

# 			if batch == True:			
# 				subprocess.call(process, shell=True)

# 				# Increment the bin number
# 				jobsInQueue = jobsInQueue + 1


# 			else:

# 				OutputDirectory = ProjectDirectory + '/Results/' + cadence + '/' + uniqueSourceName
# 				# OutputDirectory = None

# 				try:
# 					timebinResults, tsResults, photonFluxResults, photonFluxErrorResults, photonFluxUpperLimitResults, photonIndexResults, photonIndexErrorResults, fitSummary = lightcurve(uniqueSourceName, ra, dec, tstart, \
# 						tstop, association=association, dt=dt, tsMin=tsMin, fixedModel=fixedModel, fixIndex=fixIndex, adaptiveIndex=adaptiveIndex, removeWeakSources=removeWeakSources, \
# 						action=action, useMJD=True, verbose=False, OutputDirectory=OutputDirectory)

# 					Results[uniqueSourceName] = {}
# 					Results[uniqueSourceName]['timebins'] = timebinResults
# 					Results[uniqueSourceName]['ts'] = tsResults
# 					Results[uniqueSourceName]['photonFlux'] = photonFluxResults
# 					Results[uniqueSourceName]['photonFluxError'] = photonFluxErrorResults
# 					Results[uniqueSourceName]['photonFluxUpperLimit'] = photonFluxErrorResults
# 					Results[uniqueSourceName]['fitSummary'] = fitSummary

# 				except Exception, message:
# 					print message
# 					print traceback.format_exc()

# 					print "\nResults not found."
# 					Results[uniqueSourceName] = None


# 		waitTime = 0
# 		while jobsInQueue > (maxJobs-1) and batch == True:

# 			print "Jobs remaining: %s" % jobsInQueue

# 			# Wait 1 minute before polling the job statuses
# 			if test == False:
# 				time.sleep(60)				
# 				waitTime = waitTime + 1
# 				if waitTime >= 120:
# 					break
# 			else:
# 				jobsInQueue = 0

# 			# Get the number of jobs actively in the queue
# 			command = "bjobs -g %s | wc" % JobsDirectory	
# 			process = subprocess.Popen(command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, close_fds=True)
# 			lines = process.stdout.readlines()
# 			firstLine = lines[0]

# 			# Extract the number of jobs that are running
# 			try:
# 				if 'No' in firstLine.split()[0]:
# 					jobsInQueue = 0
# 				else:
# 					try:
# 						jobsInQueue = int(firstLine.split()[0]) - 1
# 					except:
# 						print "Batch system unavailable. Waiting."

# 			except Exception, message:
# 				print message
# 				print "Batch system unavailable. Waiting."
					
# 		if 'collect' in action and batch == False and stageResults == True:
# 			print "\nStaging results..."

# 			# Set the output directory within the likelihood directory 
# 			OriginalDirectory = "%s/%s" % (ResultsDirectory, uniqueSourceName)
# 			NewDirectory = ProjectDirectory + '/Results/%s/%s' % (cadence, uniqueSourceName) 
# 			print "mv %s %s" % (OriginalDirectory, NewDirectory)

# 			if test == False:
# 				try:
# 					shutil.move(OriginalDirectory, NewDirectory)
# 				except:
# 					print "Directory not found: %s" % OriginalDirectory

# 		if batch == True:
# 			print "\nJob submitted. Proceeding to the next command.\n"
# 		else:
# 			print "\nJob finished. Proceeding to the next command.\n"


# 	print "\nAll commands done."

# 	if action == 'collect' and batch == False:

# 		print "\nPickling results..."
# 		print 'Saving results to: %s' % resultsPickle
# 		pickle.dump( Results, open( resultsPickle, "wb" ) )

# 		return Results

# 	else:

# 		return




##########################################################################################

def allSkyExposureMap(sourceName, tmin, tmax, emin=100, emax=1e5, irfs='P8R3_SOURCE_V2', ROI=12, zmax=105):

	# First find where the spacecraft was pointing 
	time, RA_SCZ, DEC_SCZ = getLATPointing(sourceName, 0, 0, tmin, tmax, getFT1=False)

	# Use the boresight coordinates as fudicial values with which to calculate the all sky exposure
	sourceAnalysis(sourceName, RA_SCZ[0], DEC_SCZ[0], tmin, tmax, xref_allSky=180, yref_allSky=0, ROI=ROI, zmax=zmax, irfs=irfs, skipDiffuseResponse=True, nuke=False, makeAllSkyExposureMap=True, makeModel=False, performLikelihoodFit=False)


##########################################################################################

def getData(sourceName, ra, dec, tmin, tmax, getFT1=True, getFT2=True):

	sourceAnalysis(sourceName, ra, dec, tmin, tmax, getFT1=getFT1, getFT2=getFT2, generateFiles=False, nuke=False, performLikelihoodFit=False, makeModel=False)


##########################################################################################

def getFT2(sourceName, tmin, tmax, resolution='30s', extendedName=False, returnFilename=False, maxRandomWait=600, useDataCatalog=True, useAstroServer=False):

	# Generate the output filename
	outputDirectory = createOutputDirectory(sourceName, maxRandomWait=maxRandomWait)

	# Define the FT2 file
	if extendedName == False:
		FT2File = "%s/ft2_%s_%s.fits" % (outputDirectory, resolution, sourceName)	
	else:
		FT2File = "%s/ft2_%s_%s_%s_%s.fits" % (outputDirectory, resolution, sourceName, tmin, tmax)	

	if '1s' in resolution:
		resolution = 'output-ft2-1s'

		# Setup the FT2 parameters
		FT2_options = {'event-sample' : 'P8_P305_BASE', 'output-ft2-1s' : FT2File, 'minTimestamp' : tmin, 'maxTimestamp' : tmax}

	else:
		resolution = 'output-ft2-30s'

		# Setup the FT2 parameters
		FT2_options = {'event-sample' : 'P8_P305_BASE', 'output-ft2-30s' : FT2File, 'minTimestamp' : tmin, 'maxTimestamp' : tmax}


	# # Get the current time and the equivalent MET
	# timeSinceTrigger = getTimeSinceTrigger(tmin)
	# print "\nTime since trigger: %s seconds" % (int(timeSinceTrigger))

	# Use the data catalog if time since trigger is less than 24 hours from the trigger MET, otherwise use the astro server
	print '\nRetrieving the FT2 file...'

	if useDataCatalog == True:
		dataCatalogQuery(FT2_options, verbose=False)

	elif useAstroServer == True:
		astro_query(FT2_options, store='storeft2', verbose=True)

	# elif timeSinceTrigger < 86400:
	# 	dataCatalogQuery(FT2_options, verbose=True)

	else:
		astro_query(FT2_options, store='storeft2', verbose=True)

	# # Query the astroserver and get the FT2 file
	# print '\nRetrieving the FT2 file...' 			   	
	# astro_query(FT2_options, store='storeft2', verbose=True)
	# print "\nDone.\n"

	if os.path.isfile(FT2File) == True:
		print "\nFT2 file saved to:\n%s" % FT2File

	return FT2File


##########################################################################################

def checkDataAvailability(tmin, tmax, maxRandomWait=0, FT2File=None, cleanup=True, useDataCatalog=True, useAstroServer=None, largestAcceptableDataGap=2000, smallestAcceptableDataGap=60, resolution=1):

	# Create a temporary name
	sourceName = 'Temp'

	# Define an output directory
	OutputDirectory = "%s/Results/%s" % (LikelihoodDirectory, sourceName)

	# Delete any previous version
	if(os.path.isdir(OutputDirectory)==True):
		cmd = "rm -R %s" % OutputDirectory
		os.system(cmd)

	# Try to get the FT2 data
	FT2File = getFT2(sourceName, tmin, tmax, resolution='1s', maxRandomWait=maxRandomWait, useDataCatalog=useDataCatalog, useAstroServer=useAstroServer)

	# Proceed only if the FT2 file exists
	if os.path.isfile(FT2File) == True:

		# Import the basemap module
		from mpl_toolkits.basemap import Basemap

		# Open the FT2 file
		print "\nReading FT2 file:\n%s" % FT2File
		hdulist = astro_fits.open(FT2File)
		data = hdulist[1].data

		# Extract the navigation data
		lon = data.field('LON_GEO')
		lat = data.field('LAT_GEO')

		# Extract the navigation data
		tstart = data['START']
		tstop = data['STOP']

		# Determine the location of the spacecraft at the time of trigger
		dt = tstart-tmin

		# Define the user selected duration
		duration = tmax-tmin

		print "\nLat/Lon at %s: %s, %s" % (tstart[0], lat[0], lon[0])

		# Select the desired data
		selection = numpy.where((tstart >= tmin) & (tstop <= tmax))
		tstart = tstart[selection]
		tstop = tstop[selection]
		dt = dt[selection]
		lon = lon[selection]
		lat = lat[selection]

		print "\nAvailable Data:"
		print "Start time: %.2f, dt = [%.2f, %.2f, %.2f, ...] sec" % (tstart[0], tstart[0]-tmin, tstart[1]-tmin, tstart[2]-tmin)
		print "End time: %.2f, dt = [..., %.2f, %.2f, %.2f] sec" % (tstop[-1], tstop[-3]-tmin, tstop[-2]-tmin, tstop[-1]-tmin)
		print "\nSpacecraft location:"
		print "Start time: %.2f, lat, lon = [%.2f %.2f, %.2f %.2f, %.2f %.2f, ...] sec" % (tstart[0], lat[0], lon[0], lat[1], lon[1], lat[2], lon[2])
		print "End time: %.2f, lat, lon = [..., %.2f %.2f, %.2f %.2f, %.2f %.2f] sec" % (tstop[-1], lat[-3], lon[-3], lat[-2], lon[-2], lat[-1], lon[-1])

		percentage = (tstop[-1]-tmin)/(float(tmax-tmin)) * 100
		if percentage > 100:
			percentage = 100

		print "\nData Availability: %0.2f%%" % percentage

		# # Find the indices of good data
		# dtmin_index = numpy.where(dt > -1e99)[0][0]
		# dtmax_index = numpy.where(dt < 1e99)[0][-1]

		# # Index the data
		# dt = dt[dtmin_index:dtmax_index]
		# lon = lon[dtmin_index:dtmax_index]
		# lat = lat[dtmin_index:dtmax_index]
		# tstart = tstart[dtmin_index:dtmax_index]

		# Determine the index of the trigger time
		t0_index = numpy.argmin(numpy.abs(dt))

		# Determine the closest MET to T0
		time_closest = tstart[t0_index]

		# Determine the lat lon of the spacecraft at trigger
		lat_T0 = lat[t0_index]
		lon_T0 = lon[t0_index]

		# Define the end of run times
		tend = dt[-1]

		# Produce a graphical visualization of the data coverage
		numberOfBins = (tmax-tmin)/80
		bins = numpy.arange(tmin-tmin, tmax-tmin, numberOfBins)
		hist_results = plot.hist(tstart-tmin, bins=bins)
		binnedData = hist_results[0]
		maxData = numpy.max(binnedData)

		output = []
		output.append('%.2fs' % (tmin-tmin) + ' [')
		for datum in binnedData:
			if datum == 0:
				output.append(' ')    
			else:
				output.append('=')
				pass
			pass

		# Generate and print the data availability string
		dataAvailibility = ''.join(output)
		dataAvailibility = dataAvailibility + ('] %.2fs' % (tmax-tmin)) 

		print "\nData Coverage:"
		print dataAvailibility

		# Define an expanded SAA boundry
		lat_SAA_expanded=[ -65-5, -63-5,  -46-5,  -34+5,  -29+5,  -17+5,  1+12, 2+12,   -8+7,  -12+7,     -31,   -55-5,  -65-5]
		lon_SAA_expanded=[ -51-5,  -27+5,  49+15,  47+15,  30+15,   9+15,   -25,  -46, -79-15, -95-15,  -86-15,  -72-10,  -51-5]		

		# Make a polygon to represent the expanded SAA 
		poly_expanded = Polygon( zip(lon_SAA_expanded,lat_SAA_expanded), facecolor='red', alpha=0.4 )

		# Set a default value for the data availibility
		dataComplete = None

		# Check to see if the expanded polygon contains the spacecraft position at the start of the FT2 file 
		inSAA_T0 = poly_expanded.contains_point( (float(lon[0]),float(lat[0])) ) > 0

		# Check to see if the spacecraft was in the expanded polygon at the start of the FT2 file
		if dt[0] > resolution and dt[0] < largestAcceptableDataGap:

			if inSAA_T0 > 0:
				print "\nMissing data at:" 
				print "%.2f to %.2f, duration = %.2f" % (0, dt[0], dt[0])
				print "Spacecraft in SAA at T0"

			else:
				print "\nMissing data at:" 
				print "%.2f to %.2f, duration = %.2f" % (0, dt[0], dt[0])	
				print "Spacecraft not in SAA at T0!"
				dataComplete = False

		elif dt[0] > largestAcceptableDataGap:
			print "\nMissing data at:" 
			print "%.2f to %.2f, duration = %.2f" % (0, dt[0], dt[0])	
			dataComplete = False


		# Find all gaps greated than the current resolution
		dt_diff = dt-numpy.roll(dt,1)
		dataGapBoundries = numpy.where(dt_diff > resolution)[0]

		# Loop through each data gap and determine if they are due to the SAA
		for index in dataGapBoundries:

			tstart_gap = tstart[index-1]
			tstop_gap = tstart[index]

			gap_start = tstart_gap-tmin
			gap_stop = tstop_gap-tmin
			gap_duration = tstop_gap-tstart_gap

			if tstop_gap-tstart_gap > largestAcceptableDataGap:
				largeDataGaps = True

				print "\nMissing data at:" 
				print "%.2f to %.2f, duration = %.2f" % (gap_start, gap_stop, gap_duration)
				print "Warning: data gap longer than 2000 seconds"
				dataComplete = False
				break
	 

			# Get the lat, lon of the start of the data gap
			lat_gapStart = ( lat[index-1] )
			lon_gapStart = ( lon[index-1] )

			# Get the lat, lon of the end of the data gap
			lat_gapEnd = ( lon[index] )
			lon_gapEnd = ( lon[index] )

			# Determine if either the start or end of the data gap was inside the expanded SAA boundry
			inSAA_gapStart = poly_expanded.contains_point( (float(lon_gapStart),float(lat_gapStart)) )
			inSAA_gapEnd = poly_expanded.contains_point( (float(lon_gapStart),float(lat_gapStart)) )

			# Report being in the SAA if either side of the data gap was inside the expanded SAA boundry
			if inSAA_gapStart > 0 or inSAA_gapEnd > 0:

				print "\nMissing data at:" 
				print "%.2f to %.2f, duration = %.2f" % (gap_start, gap_stop, gap_duration)
				print "Spacecraft in SAA"

			else:

				print "\nMissing data at:" 
				print "%.2f to %.2f, duration = %.2f" % (gap_start, gap_stop, gap_duration)
				print "Spacecraft location does not correspond to the SAA"
				print "Lat/Long start: ", lat_gapStart, lon_gapStart
				print "Lat/Long stop: ", lat_gapEnd, lon_gapEnd

				# Ignore any minor data gaps less than 60 seconds (which are probably due to skims of the SAA)
				if gap_duration < smallestAcceptableDataGap:
					print "\nMissing data smaller than smallest acceptable data gap: %s seconds" % smallestAcceptableDataGap
					dataComplete = True
				else:
					dataComplete = False
					break

		# Check the end of the run, but first check if the end of the run was in the SAA
		if tend < duration-(resolution*2) and duration-tend < largestAcceptableDataGap:

			# Check to see if the expanded polygon contains the spacecraft position at the end of the FT2 file 
			inSAA = poly_expanded.contains_point( (float(lon[-1]),float(lat[-1])) ) > 0

			if inSAA > 0:
				print "\nMissing data at:" 
				print "%.2f to %.2f, duration = %.2f" % (dt[-1], duration, duration-dt[-1])			
				print "Spacecraft in SAA at tend"

			else:
				print "\nMissing data at:" 
				print "%.2f to %.2f, duration = %.2f" % (dt[-1], duration, duration-dt[-1])			
				print "Spacecraft not in SAA at tend!"
				dataComplete = False

		elif duration-tend > largestAcceptableDataGap:
			print "\nMissing data at:" 
			print "%.2f to %.2f, duration = %.2f" % (dt[-1], duration, duration-dt[-1])			
			print "End of file"
			dataComplete = False


		if dataComplete == None:
			dataComplete = True

	else:
		print "\nNo data found covering specified interval.\n"
		percentage = 0
		dataComplete = False
		inSAA_T0 = None

	if percentage > 99:
		percentage = 100


	print ""
	return percentage, dataComplete, inSAA_T0


##########################################################################################

def checkDataAvailability_Old(tmin, tmax, maxRandomWait=0, useDataCatalog=None, useAstroServer=None):

	# Create a temporary name
	sourceName = 'Temp'

	# Define an output directory
	OutputDirectory = "%s/Results/%s" % (LikelihoodDirectory, sourceName)

	# Delete any previous version
	if(os.path.isdir(OutputDirectory)==True):
		cmd = "rm -R %s" % OutputDirectory
		os.system(cmd)

	# Try to get the FT2 data
	FT2File = getFT2(sourceName, tmin, tmax, resolution='1s', maxRandomWait=maxRandomWait, useDataCatalog=useDataCatalog, useAstroServer=useAstroServer)

	# Define the FT2 file
	# FT2File = "%s/ft2_1s_%s.fits" % (OutputDirectory, sourceName)	

	if os.path.isfile(FT2File) == True:

		print "\nReading FT2 file:\n%s" % FT2File

		# Open the FT2 file
		FT2 = astro_fits.open(FT2File)
		data = FT2[1].data

		# Get the time
		tstart = data['START']
		tstop = data['STOP']
		time = tstart + (tstop - tstart)/2.0

		selection = numpy.where((tstart >= tmin) & (tstop <= tmax))

		if len(selection[0]) == 0:
			print "No data found covering specified interval.\n"
			percentage = 0
			return percentage, True

		tstart = tstart[selection]
		tstop = tstop[selection]

		print "\nAvailable Data:"
		print "Start time: %s, dt = [%.2f, %.2f, %.2f] sec" % (tstart[0], tstart[0]-tmin, tstart[1]-tmin, tstart[2]-tmin)
		print "End time: %s, dt = [%.2f, %.2f, %.2f] sec" % (tstop[-1], tstop[-3]-tmin, tstop[-2]-tmin, tstop[-1]-tmin)

		percentage = (tstop[-1]-tmin)/(float(tmax-tmin)) * 100
		if percentage > 100:
			percentage = 100

		print "\nData Availability: %0.2f%%" % percentage

		largeDataGaps = False

		dtimes = numpy.diff(tstart)
		index_dataGaps = numpy.where(dtimes > 1400)[0]	# Seconds

		if len(index_dataGaps) > 0:
			print "\nPotential missing data at:" 
			for index in index_dataGaps:
				print "%s to %s, dt = %s" % (tstart[index], tstart[index+1], tstart[index+1]-tstart[index])

				# Check to see if the data gaps are larger than the longest SAA passage
				if (tstart[index+1]-tmin) - (tstart[index]-tmin) > 2000:
					largeDataGaps = True


		# Produce a graphical visualization of the data coverage
		tmin_relative = 0
		tmax_relative = tmax-tmin

		numberOfBins=(tmax_relative-tmin_relative)/80
		bins = numpy.arange(tmin_relative, tmax_relative, numberOfBins)
		hist_results = plot.hist(tstart-tmin,bins=bins)
		binnedData = hist_results[0]
		maxData = numpy.max(binnedData)

		output = []
		output.append('%.1fs' % tmin_relative + ' [')
		for datum in binnedData:
			if datum == 0:
				output.append(' ')    
			else:
				output.append('=')
				pass
			pass

		dataAvailibility = ''.join(output)
		dataAvailibility = dataAvailibility + ('] %.1fs' % tmax_relative) 

		print "\nData Coverage:"
		print dataAvailibility


		print "\nCleaning up..."
		os.remove(FT2File)

	else:
		print "No data found covering specified interval.\n"
		percentage = 0
		largeDataGaps = True

	print "Done.\n"

	return percentage, largeDataGaps


##########################################################################################

def getLATPointing(FT2File=None, MET=None):

	print "\nReading FT2 file:\n%s" % FT2File

	# Open the FT2 file
	FT2 = astro_fits.open(FT2File)
	data = FT2[1].data

	# extract the coordinates of the spacecraft boresight
	RA_SCZ = data['RA_SCZ']
	DEC_SCZ = data['DEC_SCZ']

	# Get the time
	tstart = data['START']
	tstop = data['STOP']
	time = tstart + (tstop - tstart)/2.0

	# Find the index corresponding to the MET
	if MET != None:
		index_T0 = numpy.argmin(numpy.abs(time-MET))
	else:
		index_T0 = 0

	# Get the closest MET
	MET_closest = time[index_T0]


	print "\nLAT Pointing @ %s:\nRA = %s, Dec = %s\n" % (time[index_T0], RA_SCZ[index_T0], DEC_SCZ[index_T0])


	return time, RA_SCZ, DEC_SCZ


##########################################################################################

def getFOVEnterExitTimes(FT2File, ra, dec, MET=None, thetaMax=65, zenithMax=105, resolution='1s', returnRelativeTimes=False):

	print "\nReading FT2 file:\n%s" % FT2File

	# Open the FT2 file
	FT2 = astro_fits.open(FT2File)
	data = FT2[1].data

	# Get the time
	tstart = data['START']
	tstop = data['STOP']

	if tstop[0]-tstart[0] > 2:
		time = tstart + (tstop - tstart)/2.0
	else:
		time = tstart

	# Extract the navigation data
	lon = data.field('LON_GEO')
	lat = data.field('LAT_GEO')
	ra_zenith = data.field('RA_ZENITH')
	dec_zenith = data.field('DEC_ZENITH')
	ra_theta = data.field('RA_SCZ')
	dec_theta = data.field('DEC_SCZ')

	# Calculate the angle between the GRB and the LAT boresight
	theta = angularSeperation(ra, dec, ra_theta, dec_theta)

	# Calculate the angle between the GRB and the Earth zenith
	zenith = angularSeperation(ra, dec, ra_zenith, dec_zenith)


	inFOV = False
	enterTimes = []
	exitTimes = []

	for _theta, _zenith, _tstart in zip(theta, zenith, tstart):

		# Position enters FOV
		if _theta <= thetaMax and _zenith <= zenithMax and inFOV == False:
			inFOV = True
			enterTimes.append(_tstart)

		# Position exits FOV
		elif (_theta > thetaMax or _zenith > zenithMax) and inFOV == True:
			inFOV = False
			exitTimes.append(_tstart)

		# Position already in the FOV
		elif _theta <= thetaMax and _zenith <= zenithMax and inFOV == True:
			pass

		# Position already outside the FOV
		elif (_theta > thetaMax or _zenith > zenithMax) and inFOV == False:
			pass


	enterTimes = numpy.array(enterTimes)
	exitTimes = numpy.array(exitTimes)

	if returnRelativeTimes == True and MET != None:
		enterTimes = enterTimes - MET
		exitTimes = exitTimes - MET

	print "\nEnter and exit times:"
	for t1, t2 in zip(enterTimes, exitTimes):
		print t1, t2


	return [enterTimes, exitTimes]


##########################################################################################

def getTheta(MET, RA, Dec):

	# Create a temporary name
	sourceName = 'Temp'

	# Define an output directory
	OutputDirectory = "%s/Results/%s" % (LikelihoodDirectory, sourceName)

	# Delete any previous version
	if(os.path.isdir(OutputDirectory)==True):
		cmd = "rm -R %s" % OutputDirectory
		os.system(cmd)


	# Make sure the key value pairs are lists
	if hasattr(MET, '__iter__') == False:
		MET = [MET]

	if hasattr(RA, '__iter__') == False:
		RA = [RA]

	if hasattr(Dec, '__iter__') == False:
		Dec = [Dec]

	Theta = []

	for met, ra, dec in zip(MET, RA, Dec):

		# Try to get the FT2 data
		FT2File = getFT2(sourceName, met, met+1000, resolution='1s', maxRandomWait=0)

		print "\nReading FT2 file:\n%s" % FT2File

		# Open the FT2 file
		FT2 = astro_fits.open(FT2File)
		data = FT2[1].data

		# extract the coordinates of the spacecraft boresight
		RA_SCZ = data['RA_SCZ']
		DEC_SCZ = data['DEC_SCZ']

		# Get the time
		tstart = data['START']
		tstop = data['STOP']
		time = tstart + (tstop - tstart)/2.0

		# Find the index corresponding to the MET
		if met != None:
			index_T0 = numpy.argmin(numpy.abs(time-met))
		else:
			index_T0 = 0

		# Get the closest MET
		MET_closest = time[index_T0]

		theta =	angularSeperation(ra, dec, RA_SCZ[index_T0], DEC_SCZ[index_T0])	

		print "\nTheta Angle @ %s = %s\n" % (time[index_T0], theta)

		Theta.append(theta)

	return Theta


##########################################################################################

def inFOV(MET, RA, Dec, duration=100, useAstroServer=True, verbose=False):

	# Create a temporary name
	sourceName = 'Temp'

	# Define an output directory
	OutputDirectory = "%s/Results/%s" % (LikelihoodDirectory, sourceName)

	# Delete any previous version
	if(os.path.isdir(OutputDirectory)==True):
		cmd = "rm -R %s" % OutputDirectory
		os.system(cmd)

	loop = True
	inFOV = []

	# Make sure the key value pairs are lists
	if hasattr(MET, '__iter__') == False:
		MET = [MET]
		loop = False

	if hasattr(RA, '__iter__') == False:
		RA = [RA]

	if hasattr(Dec, '__iter__') == False:
		Dec = [Dec]

	for met, ra, dec in zip(MET, RA, Dec):

		# Try to get the FT2 data
		FT2File = getFT2(sourceName, met, met+100, resolution='1s', maxRandomWait=0, useAstroServer=useAstroServer)

		# Check to see if a file was returned
		if os.path.isfile(FT2File) == False:
			inFOV.append(False)

		print "\nReading FT2 file:\n%s" % FT2File

		# Open the FT2 file
		FT2 = astro_fits.open(FT2File)
		data = FT2[1].data

		# extract the coordinates of the spacecraft boresight
		RA_SCZ = data['RA_SCZ']
		DEC_SCZ = data['DEC_SCZ']

		# Get the time
		tstart = data['START']
		tstop = data['STOP']
		time = tstart + (tstop - tstart)/2.0

		# Get the closest MET
		theta =	angularSeperation(ra, dec, RA_SCZ, DEC_SCZ)	

		index = numpy.where(theta < 65)

		if verbose == True:
			print "tstart 	theta"
			for time, angle in zip(tstart, theta):
				print time, angle

		if len(index[0]) > 0:
			inFOV.append(True)
		else:
			inFOV.append(False)


	if loop == True:
		return inFOV
	else:
		return inFOV[0]

##########################################################################################

def installDependancies(customUserDirectory):

	# Define the default home directory
	LikelihoodDirectory_default = LikelihoodDirectory

	# Define the custom home directory
	LikelihoodDirectory = customUserDirectory

	if os.access(LikelihoodDirectory, os.W_OK) == False:

		if os.path.isdir(LikelihoodDirectory)==False:

			print "\nCreating likelihood directory:\n%s" % LikelihoodDirectory        
			cmd = "mkdir -p " + LikelihoodDirectory
			os.system(cmd)

		else:

			print "\nUsing existing directory:\n%s" % LikelihoodDirectory        

		# Define the default results directory
		ResultsDirectory = "%s/Results" % (LikelihoodDirectory)
		print "\nCreating results directory:\n%s" % ResultsDirectory        
		cmd = "mkdir -p " + ResultsDirectory
		os.system(cmd)

		# Copy over the diffuse models
		print "\nCopying over dependancies"

		cmd = "mkdir -p %s/ExtendedSources" % (LikelihoodDirectory)
		print cmd
		os.system(cmd)

		cmd = "cp -R %s/ExtendedSources/Templates  %s/ExtendedSources/Templates" % (LikelihoodDirectory_default, LikelihoodDirectory)
		print cmd
		os.system(cmd)

		cmd = "cp -R %s/Catalogs %s/Catalogs" % (LikelihoodDirectory_default, LikelihoodDirectory)
		print cmd
		os.system(cmd)

		cmd = "mkdir -p %s/DiffuseModels  %s/DiffuseModels" % (LikelihoodDirectory_default, LikelihoodDirectory)
		print cmd
		os.system(cmd)

		print "\nInstallation complete."


##########################################################################################

def makeLLE(sourceName, ra, dec, tmin, tmax, performAnalysis=True):

	# Generate the output filename
	outputDirectory = createOutputDirectory(sourceName)

	# Define the FT2 file
	FT2File = "%s/ft2_%s.fits" % (outputDirectory, sourceName)	

	# Setup the FT2 parameters
	FT2_options = {'event-sample' : 'P8_P305_BASE', 'output-ft2-30s' : FT2File, 'minTimestamp' : tmin, 'maxTimestamp' : tmax}

	# Query the astroserver and get the FT2 file
	print '\nRetrieving the FT2 file...' 			   
	astro_query(FT2_options, store='storeft2', verbose=True)
	print "\nDone.\n"

	# Nicola's LLE Routine
	try:
		import makeLLE
	except:
		print "Error: Cannot find makeLLE routine"
		return

	# Generate the LLE data
	version = 1
	makeLLE.GenerateLLE(outputDirectory, version, 'LLE', tmin, ra, dec, 30, OFFSET=0, DT=1.0, BEFORE=1000, AFTER=1000, ZENITHMAX=105, THETAMAX=80, RADIUS=-1, mode=['pha','forReal'])

	# Compute the LLE significance
	LLE_DetMaxSign,LLE_t_first, LLE_t_last = makeLLE.ComputeLLEDetection(outputDirectory, version, 'LLE', FT2File, ra, dec, tmin, NSIGMA=4.0)

	return


##########################################################################################

def plotLATFOV(MET, FT2File=None, save=False, showPlot=True, background='white', gridColor='gray', annotations=None):

	if FT2File == None:
		FT2File = getFT2('Temp', MET, MET+100, resolution='1s', maxRandomWait=0)


	# Import the GBM localization tools
	if os.path.isdir(LIGODirectory + '/Scripts') == True:
		sys.path.append(LIGODirectory + "/Scripts/GBM_Localization")
		sys.path.append(LATBADirectory + "/lib/python_rhel6-64/")	
		sys.path.append(LATBADirectory + "/bin/")		

		os.environ['LD_LIBRARY_PATH'] = os.environ['LD_LIBRARY_PATH'] + ':' + LATBADirectory + '/lib/geos-3.3.3_rhel6-64/lib'

	else:
		sys.path.append(LIGODirectory + "/Scripts/GBM_Localization")

	# Leo's lalinference post-processing subroutines
	# from lal_post_subs import *
	import lal_post_subs
	import skymap_utils_LAT

	# Open the figure and set the projection to aitoff
	figure = plot.figure(figsize=(15,8))
	ax = figure.add_subplot(111, projection='aitoff', adjustable='box', frame_on=True, axisbg=background)

	# Add a grid
	ax.grid(True, color=gridColor)

	# Hide the x-axis
	# ax.axes.xaxis.set_ticklabels([])
	labels = [item.get_text() for item in ax.get_xticklabels()]
	for index in range(len(labels)):
		labels[index] = u'%s\u00B0' % (330-(index*30))
	ax.set_xticklabels(labels)


	# Add a grid
	ax.grid(True, color=gridColor)

	#Get the closest MET
	FT2 = astro_fits.open(FT2File)
	data = FT2[1].data

	# Get the time
	tstart = data['START']
	tstop = data['STOP']
	time = tstart + (tstop - tstart)/2.0
	time_centers = tstart + (tstop - tstart)/2.0

	# Find the index corresponding to the MET
	if MET != None:
		index_T0 = numpy.argmin(numpy.abs(time_centers-MET))
	else:
		index_T0 = 0

	# Get the closest MET
	MET_closest = time_centers[index_T0]

	# plot extras
	skymap_utils_LAT.plot_sun(FT2File, ax, MET)
	skymap_utils_LAT.plot_earth(FT2File, ax, MET, color='gray')
	skymap_utils_LAT.plot_galactic_plane(ax)
	skymap_utils_LAT.plot_LAT(FT2File, ax, MET, color='#4e73ae')
	# skymap_utils_LAT.plot_contours(longitude, latitude, sig_map, [0.0027, 0.045, 0.317])

	# remove white space around figure
	spacing = 0.05
	plot.subplots_adjust(bottom=spacing, top=1-spacing, left=spacing, right=1-spacing)

	# Show a legend
	earth = mpatches.Patch(color='gray', label='Earth', alpha=0.5)
	lat = mpatches.Patch(color='#4e73ae', label='Fermi-LAT', alpha=0.5)
	galacticPlane, = plot.plot([0,0], [0,0], c='gray', label='Galactic Plane')
	plot.legend(handles=[earth,lat,galacticPlane], frameon=False, scatterpoints=1, loc = (0.855, 0.008))

	plot.annotate('MET = ' + str(int(MET_closest)), xy=(0.0525, 0.08), xytext=(0,0), xycoords='figure fraction', textcoords='offset points', fontsize=14, clip_on=False)
	# plot.annotate('T-T0 = ' + str(int(MET_closest-MET)) + ' sec', xy=(0.0525, 0.08), xytext=(0,0), xycoords='figure fraction', textcoords='offset points', fontsize=14, clip_on=False)

	if annotations != None:
		for annotation in annotations:
			ra = annotation[0]
			dec = annotation[1]
			text = annotation[2]
			try:
				color = annotation[3]
			except:
				color = 'black'

			plot.scatter(numpy.radians(180-ra), numpy.radians(dec), marker='x', s=30, color=color, edgecolor='none')
			plot.annotate(text, xy=(numpy.radians(180-ra), numpy.radians(dec)), xytext=(6,6), xycoords='data', textcoords='offset points', fontsize=14, clip_on=False)			


	# Save the plot
	if save == True:

		plotName = FT2File.replace('.fits', '_LATFOV.png')
		print "\nSaving plot to: %s" % plotName

		plot.savefig(plotName, bbox_inches='tight', dpi=100)

	else:

		plot.show()


	plot.close()


##########################################################################################

def launchFARs(ligoSkymap, numberOfRuns=1, startingRun=1, dt=10000, offsetStrategy='30Orbits'):

	print "\nUsing LIGO sky map:\n%s" % ligoSkymap
	print "\nLaunching FAR estimation runs..."

	currentRun = startingRun

	maxRun = (numberOfRuns + startingRun)

	while currentRun <= maxRun:

		if '30Orbits' in offsetStrategy:
			# Define the offset time as multiples of 28 orbits 
			offset = 171360.00 * currentRun

		# Run the ligo analysis 
		print "\nRun info:"
		print currentRun, offset

		print "LIGOAnalysis('%s', dt=%s, offset=%s, farEstimation=True) # %s" % (ligoSkymap, dt, offset, (518580081.502-offset)) 
		LIGOAnalysis(ligoSkymap, dt=dt, offset=offset, farEstimation=True)

		# Increment the run number
		currentRun = currentRun + 1


	print ""


##########################################################################################

def printFARs(MET=518580081.502, numberOfRuns=1, startingRun=1, dt=10000, offsetStrategy='30Orbits'):

	currentRun = startingRun

	maxRun = (numberOfRuns + (startingRun))

	while currentRun <= maxRun:

		if '30Orbits' in offsetStrategy:
			# Define the offset time as multiples of 28 orbits 
			offset = 171360.00 * currentRun

			print currentRun, offset, MET - offset
			
			currentRun = currentRun + 1
			

##########################################################################################


if __name__ == '__main__':

	# Parse the arguments and decide what to do
	if len(sys.argv) > 1:

		# Extact the keywords
		kwargs = {}
		for keyword in sys.argv:
			if '=' in keyword:
				key, value = keyword.split('=', 1)
				kwargs[key] = value

		# Get the required arguments
		if 'LIGOAnalysis' in kwargs:

			sourceName = sys.argv[1]
			tmin = sys.argv[2]
			tmax = sys.argv[3]

		elif 'launchFARs' in kwargs:

			# Get the ligo sky map name
			ligoSkymap = kwargs['ligoSkymap']

			if 'numberOfRuns' in kwargs:
				numberOfRuns = float(kwargs['numberOfRuns'])
			else:
				numberOfRuns = 1

			if 'startingRun' in kwargs:
				startingRun = float(kwargs['startingRun'])
			else:
				startingRun = 1


			# Launch the FAR estimation routine
			launchFARs(ligoSkymap, numberOfRuns=numberOfRuns, startingRun=startingRun, dt=10000, offsetStrategy='30Orbits')

			# Exit
			sys.exit()

		elif 'ligoSkymap' in kwargs:

			# Get the ligo sky map name
			ligoSkymap = kwargs['ligoSkymap']

			if 'sourceName' in kwargs:
				sourceName = kwargs['sourceName']
			else:
				sourceName = None

			if 'action' in kwargs:
				action = kwargs['action']
			else:
				action = 'both'

			if 'email' in kwargs:
				email = kwargs['email']
			else:
				email = 'dankocevski@gmail.com'

			if 'None' in email or 'none' in email:
				email = None

			if 'offset' in kwargs:
				offset = float(kwargs['offset'])
			else:
				offset = 0

			if 'farEstimation' in kwargs:
				farEstimation = BOOL(kwargs['farEstimation'])
			else:
				farEstimation = False

			if 'nside' in kwargs:
				nside = int(float(kwargs['nside']))
			else:
				nside = 64

			if 'forceRun' in kwargs:
				forceRun = BOOL(kwargs['forceRun'])
			else:
				forceRun = False

			if 'tsMin' in kwargs:
				tsMin = float(kwargs['tsMin'])
			else:
				tsMin = 8

			if 'test' in kwargs:
				test = BOOL(kwargs['test'])
			else:
				test = False

			if 'dt' in kwargs:
				dt = float(kwargs['dt'])
			else:
				dt = 10000

			if 'mostLikely' in kwargs:
				mostLikely = kwargs['mostLikely']
			else:
				mostLikely = None

			# Luanch the sky map
			print "LIGOAnalysis('%s', sourceName='%s', action='%s', email='%s', offset=%s, nside=%s, farEstimation=%s, forceRun=%s, test=%s, dt=%s, mostLikely=%s)" % (ligoSkymap, sourceName, action, email, offset, nside, farEstimation, forceRun, test, dt, mostLikely)			
			LIGOAnalysis(ligoSkymap, sourceName=sourceName, action=action, email=email, offset=offset, nside=nside, farEstimation=farEstimation, forceRun=forceRun, tsMin=tsMin, test=test, dt=dt, mostLikely=mostLikely)

			# Exit
			sys.exit()

		else:

			sourceName = sys.argv[1]
			ra = sys.argv[2]
			dec = sys.argv[3]
			tmin = float(sys.argv[4])
			tmax = float(sys.argv[5])

		# Set the default values
		getData = True
		generateFiles = True
		justGetData = False			
		performLikelihoodFit = True
		makeSummaryMap = False
		makeModelMap = False			
		makeLightCurve = False
		makeApertureLightCurve = False
		skipDiffuseResponse = False
		statistic = 'UNBINNED'

		# emin and emax
		if 'emin' in kwargs:
			emin = kwargs['emin']
		else:
			emin = 100

		if 'emax' in kwargs:
			emax = kwargs['emax']
		else:
			emax = 1e5
	
		if 'zmax' in kwargs:
			zmax = kwargs['zmax']
		else:
			zmax = 90

		if 'dra' in kwargs:
			dra = kwargs['dra']
		else:
			dra = 7

		if 'ddec' in kwargs:
			ddec = kwargs['ddec']
		else:
			ddec = 7

		if 'binsize' in kwargs:
			binsize = kwargs['binsize']
		else:
			binsize = 0.15

		if 'association' in kwargs:
			association = kwargs['association']

			if '3FGL_' in association or '4FGL_' in association:
				association = association.replace('_', ' ')
		else:
			association = 'none'

		if 'getData' in kwargs:
			getData = BOOL(kwargs['getData'])
		else:
			getData = True

		if 'generateFiles' in kwargs:
			generateFiles = BOOL(kwargs['generateFiles'])
		else:
			generateFiles = True

		if 'justGetData' in kwargs:
			justGetData = BOOL(kwargs['justGetData'])
		else:
			justGetData = False

		if 'statistic' in kwargs:
			statistic = kwargs['statistic']
		else:
			statistic = 'UNBINNED'

		if 'fixedModel' in kwargs:
			fixedModel = BOOL(kwargs['fixedModel'])
		else:
			fixedModel = True

		if 'performLikelihoodFit' in kwargs:
			performLikelihoodFit = BOOL(kwargs['performLikelihoodFit'])
		else:
			performLikelihoodFit = True

		if 'maketsmap' in kwargs:
			maketsmap = BOOL(kwargs['maketsmap'])
		else:
			maketsmap = False

		if 'makedtsmap' in kwargs:
			makedtsmap = BOOL(kwargs['makedtsmap'])
		else:
			makedtsmap = False

		if 'LIGOAnalysis' in kwargs:
			LIGOAnalysis = BOOL(kwargs['LIGOAnalysis'])
		else:
			LIGOAnalysis = False

		if 'makeModelMap' in kwargs:
			makeModelMap = BOOL(kwargs['makeModelMap'])
		else:
			makeModelMap = False

		if 'makeSummaryMap' in kwargs:
			makeSummaryMap = BOOL(kwargs['makeSummaryMap'])
		else:
			makeSummaryMap = False

		if 'cleanup' in kwargs:
			cleanup = BOOL(kwargs['cleanup'])
		else:
			cleanup = True

		if 'cleanupAll' in kwargs:
			cleanupAll = BOOL(kwargs['cleanupAll'])
		else:
			cleanupAll = False

		if 'nuke' in kwargs:
			nuke = BOOL(kwargs['nuke'])
		else:
			nuke = False

		if 'skipDiffuseResponse' in kwargs:
			skipDiffuseResponse = BOOL(kwargs['skipDiffuseResponse'])
		else:
			skipDiffuseResponse = False

		if 'removeCatalogSources' in kwargs:
			removeCatalogSources  = BOOL(kwargs['removeCatalogSources'])
		else:
			removeCatalogSources  = False

		if 'maxJobs' in kwargs:
			maxJobs = kwargs['maxJobs']
		else:
			maxJobs = 1000

		if 'irfs' in kwargs:
			irfs = kwargs['irfs']
		else:
			irfs = 'P8R3_SOURCE_V2'

		if 'makeAllSkyExposureMap' in kwargs:
			makeAllSkyExposureMap  = BOOL(kwargs['makeAllSkyExposureMap'])
		else:
			makeAllSkyExposureMap  = False

		if 'picklefile' in kwargs:
			picklefile = kwargs['picklefile']
		else:
			picklefile = None

		if 'test' in kwargs:
			test = BOOL(kwargs['test'])
		else:
			test = False

		if 'verbose' in kwargs:
			verbose = BOOL(kwargs['verbose'])
		else:
			verbose = False

		if 'tsMin' in kwargs:
			tsMin = float(kwargs['tsMin'])
		else:
			tsMin = 25

		if 'ROI' in kwargs:
			ROI = kwargs['ROI']
		else:
			ROI = 12

		if 'makePhotonProbs' in kwargs:
			makePhotonProbs = BOOL(kwargs['makePhotonProbs'])
		else:
			makePhotonProbs = False

		if 'makePhotonMap' in kwargs:
			makePhotonMap = BOOL(kwargs['makePhotonMap'])
		else:
			makePhotonMap = False

		if 'useDataCatalog' in kwargs:
			useDataCatalog = BOOL(kwargs['useDataCatalog'])
		else:
			useDataCatalog = True

		if 'useAstroServer' in kwargs:
			useAstroServer = BOOL(kwargs['useAstroServer'])
		else:
			useAstroServer = False

		if 'makeLightcurve' in kwargs:
			makeLightcurve = BOOL(kwargs['makeLightcurve'])
		else:
			makeLightcurve = False

		if 'dt' in kwargs:
			dt = float(kwargs['dt'])
		else:
			dt = None

		if 'action' in kwargs:
			action = kwargs['action']
		else:
			action = 'both'

		if 'useMJD' in kwargs:
			useMJD = BOOL(kwargs['useMJD'])
		else:
			useMJD = False

		if 'removeWeakSources' in kwargs:
			removeWeakSources = BOOL(kwargs['removeWeakSources'])
		else:
			removeWeakSources = False

		if 'xlog' in kwargs:
			xlog = BOOL(kwargs['xlog'])
		else:
			xlog = False

		if 'ylog' in kwargs:
			ylog = BOOL(kwargs['ylog'])
		else:
			ylog = False			

		if 'freeVariableSources' in kwargs:
			freeVariableSources = BOOL(kwargs['freeVariableSources'])
		else:
			freeVariableSources = False


		if 'use4FGL' in kwargs:
			use4FGL = BOOl(kwargs['use4FGL'])
		else:
			use4FGL = True


		if 'makeAGNLightcurves' in kwargs:
			makeAGNLightcurves = BOOL(kwargs['makeAGNLightcurves'])
		else:
			makeAGNLightcurves = False

		if 'maxJobRuntime' in kwargs:
			maxJobRuntime = kwargs['maxJobRuntime']
		else:
			maxJobRuntime = '120'

		if 'repositoryJob' in kwargs:
			repositoryJob = BOOL(kwargs['repositoryJob'])
		else:
			repositoryJob = False

		if 'performPrefit' in kwargs:
			performPrefit = BOOL(kwargs['performPrefit'])
		else:
			performPrefit = False


		if 'performFreeIndexFit' in kwargs:
			performFreeIndexFit = BOOL(kwargs['performFreeIndexFit'])
		else:
			performFreeIndexFit = True

		# Set some defaults if this is a tsmap request
		if maketsmap == True:
			performLikelihoodFit = True

		if 'plotFit' in kwargs:
			plotFit = BOOL(kwargs['plotFit'])
		else:
			plotFit = False

		# Create a distributed ts map
		if makedtsmap == True:

			dtsmap(sourceName, ra, dec, tmin, tmax, dra=dra, ddec=ddec, binsize=binsize, action='submit', irfs=irfs, verbose=True, maxJobs=maxJobs, test=False)

			sys.exit()

		# Create a lightcurve 
		elif makeLightcurve == True:

			# Add the underscore back into the association string
			if '3FGL ' in association or '4FGL ' in association:
				association = association.replace(' ', '3FGL_')

			lightcurve(sourceName, ra, dec, tmin=tmin, tmax=tmax, dt=dt, tsMin=tsMin, fixedModel=fixedModel, action=action, association=association, useMJD=useMJD, \
				emoveWeakSources=removeWeakSources, xlog=xlog, ylog=ylog, test=test, maxJobRuntime=maxJobRuntime, statistic=statistic, freeVariableSources=freeVariableSources)

			sys.exit()

		# elif makeAGNLightcurves == True:
		# 	# sampleFile = '/sdf/group/kipac/u/kocevski/Data3/AGN/Sample/LATopt_list_final.csv'
		# 	sampleFile = '/sdf/group/kipac/u/kocevski/Data3/AGN/Sample/FailedJobs.csv'
		# 	launchAGNJobs(sampleFile, 239557418, 543167018, dt, test=test, action=action, maxJobRuntime=maxJobRuntime)

		# 	sys.exit()
			
		# Create an all sky exposure map
		elif makeAllSkyExposureMap == True:

			allSkyExposureMap(sourceName, tmin=tmin, tmax=tmax, irfs=irfs)

			sys.exit()

		# Run a point source likelihood analysis
		else:

			sourceAnalysis(sourceName, ra, dec, tmin, tmax, emin=emin, emax=emax, zmax=zmax, dra=dra, ddec=ddec, tsmapBinSize=binsize, tsMin=tsMin, ROI=ROI, \
				association=association, irfs=irfs, getData=getData, generateFiles=generateFiles, justGetData=justGetData, statistic=statistic, \
				performLikelihoodFit=performLikelihoodFit, maketsmap=maketsmap, makeSummaryMap=makeSummaryMap, makeModelMap=makeModelMap, cleanup=cleanup, \
				cleanupAll=cleanupAll, skipDiffuseResponse=skipDiffuseResponse, nuke=nuke, makePhotonProbs=makePhotonProbs, makePhotonMap=makePhotonMap, \
				useDataCatalog=useDataCatalog, useAstroServer=useAstroServer, fixedModel=fixedModel, removeWeakSources=removeWeakSources, freeVariableSources=freeVariableSources, \
				use4FGL=use4FGL, repositoryJob=repositoryJob, performPrefit=performPrefit, performFreeIndexFit=performFreeIndexFit, verbose=verbose, removeCatalogSources=removeCatalogSources, \
				plotFit=plotFit)

	else:	

		print "usage: LikelihoodAnalysis, sourceName, ra, dec, tmin, tmax, emin=emin, emax=emax, association=association, getData=getData, generateFiles=generateFiles, \
		justGetData=justGetData, fixedModel=fixedModel, statistic=statistic, performLikelihoodFit=performLikelihoodFit, maketsmap=tsmap, makeSummaryMap=makeSummaryMap, \
		makeModelMap=makeModelMap, makeLightCurve=makeLightCurve, makeApertureLightCurve=makeApertureLightCurve, cleanup=cleanup, skipDiffuseResponse=skipDiffuseResponse)"
		sys.exit()


		
