IMAGE_BUILDER ?= ghcr.io/bing-jian/gmmreg-builder:latest
IMAGE_TESTER  ?= ghcr.io/bing-jian/gmmreg-tester:latest
DATA_DIR      ?= $(PWD)/data

.PHONY: build-builder compile test shell-builder build-tester build demo run-dragon run-lounge shell gui clean

# Build the C++ build environment image (toolchain, GoogleTest and Eigen).
build-builder:
	docker build -f Dockerfile.builder -t $(IMAGE_BUILDER) .

# Compile the C++ binary by mounting the source tree into the builder image.
# Output lands in C++/build/ on the host.
compile: build-builder
	docker run --rm -v $(PWD)/C++:/workspace/C++ $(IMAGE_BUILDER)

# Build or update only C++/build/gmmreg_demo, which the web GUI runs. Files are
# owned by you, and only what changed is recompiled; rerun after C++ changes.
demo:
	docker run --rm --user "$$(id -u):$$(id -g)" -v "$(PWD)/C++:/workspace/C++" \
		$(IMAGE_BUILDER) bash -c \
		"cmake -B build -S . -DCMAKE_BUILD_TYPE=Release && \
		 cmake --build build --parallel $$(nproc) --target gmmreg_demo"

# Build and run all CTest unit tests inside the builder container.
test: build-builder
	docker run --rm -v $(PWD)/C++:/workspace/C++ $(IMAGE_BUILDER) bash -c \
		"rm -rf build/CMakeCache.txt build/CMakeFiles && \
		 cmake -B build -S . -DCMAKE_BUILD_TYPE=Release && \
		 cmake --build build --parallel $$(nproc) && \
		 ctest --test-dir build --output-on-failure"

# Open an interactive shell in the builder container with source and data mounted.
shell-builder: build-builder
	docker run --rm -it \
		-v $(PWD)/C++:/workspace/C++ \
		-v $(PWD)/expts:/workspace/expts \
		-v $(DATA_DIR):/workspace/data \
		$(IMAGE_BUILDER) bash

# Build the Python test environment image (depends on builder image).
build-tester: build-builder
	docker build -f Dockerfile.tester -t $(IMAGE_TESTER) .

# Build both images (does not compile C++; run 'make compile' separately).
build: build-tester

run-dragon:
	docker run --rm \
		-v $(PWD)/expts:/workspace/expts \
		-v $(PWD)/C++/build:/workspace/C++/build:ro \
		-v $(DATA_DIR):/workspace/data:ro \
		$(IMAGE_TESTER) \
		expts/dragon/run.sh $(ARGS)

run-lounge: build-tester
	docker run --rm \
		-v $(PWD)/expts:/workspace/expts \
		-v $(PWD)/C++/build:/workspace/C++/build:ro \
		-v $(DATA_DIR):/workspace/data:ro \
		$(IMAGE_TESTER) \
		expts/lounge/run.sh $(ARGS)

shell: build-tester
	docker run --rm -it \
		-v $(PWD)/expts:/workspace/expts \
		-v $(PWD)/C++/build:/workspace/C++/build \
		-v $(DATA_DIR):/workspace/data \
		$(IMAGE_TESTER) bash

# Serve the web GUI on http://localhost:8765 (needs gmmreg_demo; see webapp/README.md).
gui:
	python3 webapp/server.py

clean:
	docker rmi $(IMAGE_BUILDER) $(IMAGE_TESTER)
