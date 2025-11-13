CXX := g++
CXXFLAGS := -std=c++17 -Wall -Iinclude
SRC_DIR := src
COMP_DIR := examples
OBJ_DIR := obj
BIN_DIR := bin

SRC_FILES := $(wildcard $(SRC_DIR)/*.cpp)
COMP_FILES := $(wildcard $(COMP_DIR)/*.cpp)

COMP_PROGRAMS := $(patsubst $(COMP_DIR)/%.cpp,$(BIN_DIR)/%,$(COMP_FILES))

all: $(COMP_PROGRAMS)

$(BIN_DIR)/%: $(OBJ_DIR)/%.o $(SRC_FILES:$(SRC_DIR)/%.cpp=$(OBJ_DIR)/%.o)
	@mkdir -p $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $^ -o $@

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(OBJ_DIR)/%.o: $(COMP_DIR)/%.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -c $< -o $@
clean:
	rm -rf $(OBJ_DIR) $(BIN_DIR)

.PHONY: all clean
