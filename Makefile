FC = gfortran
FCFLAGS = -O3
LIBS = -llapack -lblas

FFTW_PATH = $(HOME)/opt/usr/local/fftw/fftw-3.3.10
LDFLAGS = -L$(FFTW_PATH)/lib -lfftw3 -lm

TARGET = main
SRC = fftw3.f90 poly.f90 cheb.f90 func.f90 main.f90

all: $(TARGET)

$(TARGET): $(SRC)
	$(FC) $(FCFLAGS) $(INCLUDES) $(SRC) -o $(TARGET) $(LDFLAGS) $(LIBS)

clean:
	rm -f $(TARGET) *.mod *.o

