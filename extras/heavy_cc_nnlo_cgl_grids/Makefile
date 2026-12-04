# Shared library with the coefficient functions of ccdis-massive-nnlo and the C interface capi.f90.
# CGL is a checkout of that code, already built with its own configure and make (see README.md).
CGL    = ccdis-massive-nnlo
FC     = gfortran
FFLAGS = -O3 -ffree-line-length-none -ffp-contract=off -fPIC

# the objects of the coefficient functions: everything but the Monte Carlo program
OBJS = $(filter-out $(addprefix $(CGL)/obj/,main.o integrand.o vegas.o),$(wildcard $(CGL)/obj/*.o))

libccdis.so: capi.f90 $(OBJS)
	$(FC) $(FFLAGS) -shared -I$(CGL)/obj -o $@ $^

clean:
	rm -f libccdis.so ccdis_capi.mod
