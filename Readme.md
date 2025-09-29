# omnideconv-method-dwls


Containerized SCDC method (installs from `omnideconv/SCDC`). Provides a subcommand-based CLI.


## Build


```bash
    docker build -t lorenzomerotto/omnideconv-scdc:0.1.0 --build-arg SCDC_GITHUB_REF=v0.1.0 .