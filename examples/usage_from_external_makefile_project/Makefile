MOONOLITH_INSTALLATION_PATH=$(MOONOLITH_DIR)

include $(MOONOLITH_DIR)/config/moonolith-config.makefile

INCLUDES:=$(MOONOLITH_INCLUDES)
LIBS:=$(MOONOLITH_LIBRARIES)
CXX_FLAGS:=-std=c++11
DATA_PATH=../data

all: evt_exe

evt_exe: ../example_variational_transfer.cpp $(MOONOLITH_LIBRARIES)
	$(CXX) $(CXX_FLAGS) ../example_variational_transfer.cpp $(INCLUDES) -o evt_exe $(LIBS)

clean:
	rm -f evt_exe

run: evt_exe
	mpiexec -np 3 ./evt_exe $(DATA_PATH)

.PHONY: clean run

