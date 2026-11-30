# ASC-ODE

ASC-ODE is a small C++ project for solving ordinary differential equations (ODEs) as initial-value problems,

$$
\mathbf y'(t)=f(\mathbf y(t)), \qquad \mathbf y(0)=\mathbf y_0.
$$

## Set up and run with Docker

Initialize the linear algebra submodule from the repository root:

```bash
git submodule update --init --recursive
```

Build and start the development container. It mounts the repository at `/workspace` and starts the Jupyter Book preview, available at `localhost:3000`:

```bash
docker compose up --build -d dev
```

Open a shell in the running container:

```bash
docker compose exec dev sh
```

From that shell, configure and build the C++ demos:

```bash
cmake -S . -B build
cmake --build build
```

Now you can run the single mass–spring demo `demos/test_ode` inside your container:

```bash
cd build
test_ode
```

To stop the container after finishing, run `docker compose down` from the repository root.
