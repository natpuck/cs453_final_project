{
  description = "Project 3: Vector field visualization";

  inputs.nixpkgs.url = "nixpkgs/nixos-26.05";

  outputs = { self, nixpkgs }: {
    packages.x86_64-linux.default =
      with import nixpkgs { system = "x86_64-linux"; };
      stdenv.mkDerivation {
        pname = "olic";
        version = "0.3.0";
        src = self;
        nativeBuildInputs = [
          cmake
          ninja
          clang
          lld
          libllvm # For llvm strip, ranlib, ar
          autoPatchelfHook # For runtimeDependencies
	  stb
        ];
        buildInputs = [
          glew
          libglut
        ];
        runtimeDependencies = [
          python313
          python313Packages.pillow
        ];
        cmakeFlags = [
          "-D CMAKE_TOOLCHAIN_FILE=llvm-toolchain.cmake"
          "-D OpenGL_GL_PREFERENCE=GLVND"
        ];
      };
  };
}
