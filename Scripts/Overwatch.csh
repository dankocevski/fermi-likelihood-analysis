#!/bin/csh

if ( $#argv == 0 ) then
	set email = dankocevski@gmail.com
endif

if ( $#argv == 1 ) then
	if($1 =~ *"@"*) then
		set email = $1
	else
		set email = dankocevski@gmail.com
	endif
endif


set directory = /sdf/group/kipac/u/kocevski/Data3/LIGO/New/
set count = 0

# Count the number of files in the directory
set count=`ls -a ${directory} | wc | awk '{print $1}'`

# An empty directory always contains "." and "..", so count == 2
if ( "${count}" == 3 ) then 
		
    # Get the name of the new file
	set filename = `ls ${directory}`
	set ligoSkyMap = ${directory}$filename

	echo ""
	echo "Found LIGO sky map: $ligoSkyMap"
	echo "Launching analysis..."

	# Setup the enviroment
	goheadas
	goFermiTools

	# Launch the process
	# source /sdf/group/kipac/u/kocevski/Data3/Likelihood/Scripts/SetupScienceTools_10-01-01.csh
	/sdf/group/kipac/u/kocevski/Data3/Likelihood/Scripts/LikelihoodAnalysis.py ligoSkymap=$ligoSkyMap email=$email action=both

endif

if ( "${count}" > 3 ) then 
	echo "Found more than 1 sky map. Exiting."
	echo ""
	ls -la ${directory}
endif

