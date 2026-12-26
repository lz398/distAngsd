#modied from htslib makefile
FLAGS=-ggdb -std=gnu99

CFLAGS += $(FLAGS)

CSRC = $(wildcard *.c)
CXXSRC = $(wildcard *.cpp)
OBJ = $(CSRC:.c=.o) $(CXXSRC:.cpp=.o)

LIBS = -lz -llzma -lbz2 -lpthread -lcurl

all: distAngsd

.PHONY: all clean test .htslib

# BAMDIR=""
# BDIR=$(realpath $(BAMDIR))

#htslib is handled as in angsd:
# make                      fetch and build the newest htslib develop in ./htslib
# make HTSSRC=/path/htslib  use a local htslib that is already built
# make HTSSRC=systemwide    use the systemwide installation
ifeq ($(HTSSRC),systemwide)
$(info HTSSRC set to systemwide; assuming systemwide installation)
LIBS := -lhts $(LIBS)
else
ifdef HTSSRC
$(info HTSSRC defined: $(HTSSRC))
else
$(info HTSSRC not defined; using ./htslib (newest htslib develop, fetched by make))
HTSSRC := $(CURDIR)/htslib
HTSLIB_DEP := .htslib
endif
INCS += -I"$(HTSSRC)"
LIBHTS := $(HTSSRC)/libhts.a
LIBS := $(LIBHTS) $(LIBS)
endif

ifdef EIGEN
$(info EIGEN defined)
INCS += -I"$(realpath $(EIGEN))"
endif

HTSLIB_URL    = https://github.com/samtools/htslib.git
HTSLIB_BRANCH = develop

# - no ./htslib: clone it
# - ./htslib is a git checkout: move it to the newest develop (keep the old one if offline)
# - ./htslib without .git (release tarball): build it as shipped
.htslib:
	@if [ ! -e htslib/Makefile ]; then \
	  git clone --branch $(HTSLIB_BRANCH) --recurse-submodules $(HTSLIB_URL) htslib || exit 1; \
	elif [ -e htslib/.git ]; then \
	  if git -C htslib fetch -q --tags $(HTSLIB_URL) $(HTSLIB_BRANCH); then \
	    git -C htslib checkout -q FETCH_HEAD && git -C htslib submodule update -q --init --recursive || exit 1; \
	  else \
	    echo "Warning: could not fetch htslib $(HTSLIB_BRANCH); building with the existing ./htslib"; \
	  fi; \
	fi
	$(MAKE) -C htslib lib-static

-include $(OBJ:.o=.d)

#objects include htslib headers, so ./htslib must be in place first (also with make -j)
$(OBJ): | $(HTSLIB_DEP)

%.o: %.c
	$(CC) -c  $(CFLAGS) $(INCS) $*.c
	$(CC) -MM $(CFLAGS) $(INCS) $*.c >$*.d

%.o: %.cpp
	$(CXX) -c  $(CXXFLAGS) $(INCS) $*.cpp
	$(CXX) -MM $(CXXFLAGS) $(INCS) $*.cpp >$*.d

ifdef HTSLIB_DEP
$(LIBHTS): | $(HTSLIB_DEP) ;
endif

distAngsd: $(OBJ) $(LIBHTS)
	$(CXX) $(FLAGS) $(LDFLAGS) -o distAngsd *.o $(LIBS)

clean:
	rm  -f distAngsd *.o *.d

test:
	echo "Only subset of analyses is being tested";
	cd test; ./testAll.sh;
