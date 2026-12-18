#!/usr/bin/env python

import os
import numpy
from astropy.table import Table

# Define the list of GRB and solar flares to exclude
GRBs ='/afs/slac/g/glast/users/omodei/GBMTRIGCAT-v2/DATA/GRB_075MEV_P8_SOURCE/GRB_075MEV_P8_SOURCE_jean.txt'
solarFlares = '/afs/slac/g/glast/users/omodei/SunMonitor_P8/SUN-ORB-TEST/SUN-ORB-TEST_jean.txt'

# Define the location of the gti files
GRBs_gti = '/nfs/farm/g/glast/g/LCRepository/Likelihood/GTIs/nogrb.gti'
solarFlares_gti = '/nfs/farm/g/glast/g/LCRepository/Likelihood/GTIs/nosolarflares.gti'


##########################################################################################

def updateGTIs(tsMinGRBs=25, tsMinSolar=25, overwrite=True):	

	# parse the file containing the solar flare IDs
	print '\nReading:\n%s' % solarFlares
	if os.path.isfile(solarFlares):

		names, ra, dec, met, tstart, tstop, ts = numpy.loadtxt(solarFlares, dtype='str', delimiter=',', unpack=True)

		ra = ra.astype(float)
		dec = dec.astype(float)
		met = met.astype(float)
		tstart = tstart.astype(float)
		tstop = tstop.astype(float)

		met_start = met
		met_stop = met + tstop

	if os.path.isfile(solarFlares_gti):

		table =  Table.read(solarFlares_gti)
		comments = table['Comment']

		for i in numpy.arange(len(names)):
			if names[i] in comments:
				continue
			else:
				if ts[i] >= tsMinSolar:
					print "Adding row: %s %s %s" & zip(met_start[i], met_stop[i], names[i])
					table.add_row([met_start[i], met_stop[i], names[i]])

		data.write(solarFlares_gti, overwrite=overwrite)
		print "Bad GTI file saved to:\n%s" % solarFlares_gti



	# parse the file containing the GRB IDs
	print '\nReading:\n%s' % GRBs
	if os.path.isfile(GRBs):

		names, ra, dec, met, tstart, tstop, ts = numpy.loadtxt(GRBs, dtype='str', delimiter=',', unpack=True)

		ra = ra.astype(float)
		dec = dec.astype(float)
		met = met.astype(float)
		tstart = tstart.astype(float)
		tstop = tstop.astype(float)

		met_start = met
		met_stop = met + tstop

	if os.path.isfile(GRBs_gti):

		table =  Table.read(GRBs_gti)

		comments = table['Comment']

		for i in numpy.arange(len(names)):
			if names[i] in comments:
				continue
			else:
				if ts[i] >= tsMinSolar:
					print "Adding row: %s %s %s" & zip(met_start[i], met_stop[i], names[i])
					table.add_row([met_start[i], met_stop[i], names[i]])

		data.write(GRBs_gti, overwrite=overwrite)
		print "Bad GTI file saved to:\n%s" % GRBs_gti


##########################################################################################

def clearGTIs():	

	print '\nClearing:\n%s' % GRBs_gti
	table =  Table.read(GRBs_gti)
	numberOfRows = len(table.as_array())

	while numberOfRows > 0:
		table.remove_row(0)
		numberOfRows = len(table.as_array())
		data.write(GRBs_gti, overwrite=True)

	print "Done."


	print '\nClearing:\n%s' % solarFlares_gti
	table =  Table.read(solarFlares_gti)
	numberOfRows = len(table.as_array())

	while numberOfRows > 0:
		table.remove_row(0)
		numberOfRows = len(table.as_array())
		data.write(solarFlares_gti, overwrite=True)

	print "Done."



##########################################################################################


if __name__ == '__main__':

	updateGTIs()
