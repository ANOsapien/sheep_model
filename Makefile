.PHONY: all run clean

CXX = g++
CXXFLAGS = -O3 -std=c++17 -Wall
EXECUTABLE = simulate
PYTHON_SCRIPT = visualise_2.py

all: $(EXECUTABLE)

$(EXECUTABLE): VE_CF_2.cpp
	$(CXX) $(CXXFLAGS) -o $(EXECUTABLE) VE_CF_2.cpp

run: $(EXECUTABLE)
	./$(EXECUTABLE)
	python3 $(PYTHON_SCRIPT)

clean:
	rm -f $(EXECUTABLE) simulation_data.txt
	rm -rf __pycache__

.PHONY: sim
sim: $(EXECUTABLE)
	./$(EXECUTABLE)

.PHONY: vis
vis:
	python3 $(PYTHON_SCRIPT)