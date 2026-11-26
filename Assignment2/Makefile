# Makefile for Assignment 2
# Compiles src.c with mpicc

CC      = mpicc
CFLAGS  = -O2 -Wall
LDFLAGS = -lm
TARGET  = stencil
SRC     = src.c

all: $(TARGET)

$(TARGET): $(SRC)
	$(CC) $(CFLAGS) -o $(TARGET) $(SRC) $(LDFLAGS)

clean:
	rm -f $(TARGET)

.PHONY: all clean
