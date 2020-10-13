# Copyright 2013-2020 Lawrence Livermore National Security, LLC and other
# Spack Project Developers. See the top-level COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

# ----------------------------------------------------------------------------
# If you submit this package back to Spack as a pull request,
# please first remove this boilerplate and all FIXME comments.
#
# This is a template package file for Spack.  We've put "FIXME"
# next to all the things you'll want to change. Once you've handled
# them, you can save this file and test your package like this:
#
#     spack install par-moonolith
#
# You can edit this file again by typing:
#
#     spack edit par-moonolith
#
# See the Spack documentation for more information on packaging.
# ----------------------------------------------------------------------------

from spack import *


class ParMoonolith(CMakePackage):
    """Library for parallel intersection detection, automatic load-balancing, and variational transfer."""

    homepage = "https://bitbucket.org/zulianp/par_moonolith"
    url      = "https://bitbucket.org/zulianp/par_moonolith/get/v1.tar.gz"
    git      = "https://bitbucket.org/zulianp/par_moonolith/"

    maintainers = ['patrick zulian']
    version('1', sha256='6854b4001c8db95e1088f9bd3db85014c8a011d6fcfd3f81741ba4f8813037c3')
    version('development', branch='development')
    version('master', branch='master')

    depends_on('cmake', type='build')
    depends_on('mpi')
    depends_on('lapack')

    #####################################
    variant("shared", default=True, description="build as shared library")
    variant('double', default=True, description='Switches between single and double precision')
    variant('int64',  default=True, description='Compile with 64bit indices')
    #####################################

    def cmake_args(self):
        spec = self.spec
        options = []

        if "+pic" in spec:
            options.append("-DCMAKE_POSITION_INDEPENDENT_CODE=ON")

        options.append('-DBUILD_SHARED_LIBS=%s' % ('+shared' in self.spec))
        options.append('-DMOONOLITH_HAVE_DOUBLE_PRECISION=%s' % ('+double' in self.spec))
        options.append('-DMOONOLITH_HAVE_SINGLE_PRECISION=%s' % ('+double' not in self.spec))

        if "+int32" in spec or "~int64" in spec:
            options.append("-DMOONOLITH_INDEX_SIZE=32")

        return options



