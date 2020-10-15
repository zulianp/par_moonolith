MOONOLITH_INSTALLATION_PATH=$(MOONOLITH_DIR)

include $(MOONOLITH_DIR)/config/moonolith-config.makefile

INCLUDES:=$(MOONOLITH_INCLUDES)
LIBS:=$(MOONOLITH_LIBRARIES)
CXX:=$(MOONOLITH_CXX_COMPILER)
CC:=$(MOONOLITH_C_COMPILER)
CXX_FLAGS:=-std=c++11

all: evt_exe

evt_exe: ../example_variational_transfer.cpp $(MOONOLITH_LIBRARIES)
	$(CXX) $(CXX_FLAGS) ../example_variational_transfer.cpp $(INCLUDES) -o evt_exe $(LIBS)

clean:
	rm -f evt_exe

run: evt
	mpiexec -np 3 ./evt_exe

.PHONY: clean run

