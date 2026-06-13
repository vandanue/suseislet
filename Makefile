# =============================================================
# Makefile  --  SU Seislet Transform Project
#
# USAGE:
#   make              compile all programs
#   make install      copy programs to $CWPROOT/bin
#   make clean        remove .o files and executables
#
# ALL THREE PROGRAMS ARE NOW READY:
#   suthreshold  suseislet  sudip
# =============================================================

CWPROOT = /home/vandanu/programs/SeisUnix
BINDIR  = $(CWPROOT)/bin
INCDIR  = $(CWPROOT)/include
LIBDIR  = $(CWPROOT)/lib

CC      = gcc

# -I/usr/include/tirpc  needed on modern Ubuntu/Debian where XDR
# functions (xdr_float, xdr_int, etc.) were moved out of glibc
# into the separate libtirpc package.
# Install with:  sudo apt install libtirpc-dev
CFLAGS  = -O2 -Wall -I$(INCDIR) -I. -I/usr/include/tirpc

# SU links against three static libraries + libm + libtirpc
# libtirpc provides the xdr_* functions used by SU's fgettr/fputtr
SULIBS  = $(LIBDIR)/libsu.a \
           $(LIBDIR)/libpar.a \
           $(LIBDIR)/libcwp.a \
           -lm -ltirpc

# =============================================================
# All programs
# =============================================================
PROGS = suthreshold suseislet sudip

all: $(PROGS)


# -------------------------------------------------------------------
# suthreshold
#   Amplitdue thresholding in the seislet domain
#   Sources: suthreshold.c  threshold.c  suutils.c
# -------------------------------------------------------------------
THRESH_OBJS = suthreshold.o threshold.o suutils.o

suthreshold: $(THRESH_OBJS)
	$(CC) -o $@ $^ $(SULIBS)
	@echo ">>> Built: suthreshold"

suthreshold.o : suthreshold.c threshold.h suutils.h
threshold.o   : threshold.c   threshold.h


# -------------------------------------------------------------------
# suseislet
#   Forward / inverse seislet transform
#   Sources: suseislet.c  seislet.c  predict.c  pwd.c
#            apfilt.c     suband.c   suutils.c
# -------------------------------------------------------------------
SEISLET_OBJS = suseislet.o seislet.o predict.o pwd.o \
               apfilt.o suband.o suutils.o

suseislet: $(SEISLET_OBJS)
	$(CC) -o $@ $^ $(SULIBS)
	@echo ">>> Built: suseislet"

suseislet.o : suseislet.c seislet.h suutils.h
seislet.o   : seislet.c   seislet.h predict.h suutils.h
predict.o   : predict.c   predict.h pwd.h suband.h suutils.h
pwd.o       : pwd.c       pwd.h     apfilt.h
apfilt.o    : apfilt.c    apfilt.h
suband.o    : suband.c    suband.h


# -------------------------------------------------------------------
# sudip
#   2-D dip estimation using plane-wave destruction
#   Sources: sudip.c  dip2.c  allp2.c  div2.c
#            sudivutil.c  apfilt.c  suutils.c
# -------------------------------------------------------------------
DIP_OBJS = sudip.o dip2.o allp2.o div2.o \
           sudivutil.o apfilt.o suutils.o

sudip: $(DIP_OBJS)
	$(CC) -o $@ $^ $(SULIBS)
	@echo ">>> Built: sudip"

sudip.o     : sudip.c     dip2.h suutils.h
dip2.o      : dip2.c      dip2.h allp2.h div2.h suutils.h
allp2.o     : allp2.c     allp2.h apfilt.h suutils.h
div2.o      : div2.c      div2.h sudivutil.h
sudivutil.o : sudivutil.c sudivutil.h suutils.h


# -------------------------------------------------------------------
# Generic rule: compile any .c to .o
# -------------------------------------------------------------------
%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@


# -------------------------------------------------------------------
# Install compiled programs into SU's bin directory
# -------------------------------------------------------------------
install: $(PROGS)
	@cp $(PROGS) $(BINDIR)
	@echo "Installed to $(BINDIR):"
	@for p in $(PROGS); do echo "  $$p"; done


# -------------------------------------------------------------------
# Remove build artefacts
# -------------------------------------------------------------------
clean:
	rm -f *.o $(PROGS)
	@echo "Cleaned."


.PHONY: all install clean
