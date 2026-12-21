# Production monolith image for sylphd:
#   - sylphd[server] (prebuilt release wheels in dist/: no Rust, no compiler)
#   - Caddy (single static binary for automatic HTTPS + optional web UI)
#   - aria2c (fast resumable database downloads in `sylphd-setup`)
#   - web/ static app (with web/wasm/ when built by the release workflow)
#   - Helper scripts on PATH: sylphd-setup, sylphd-serve, sylphd-serve-caddy
#
# See docs/install.md ("With Docker / Podman") for usage.
FROM docker.io/library/caddy:2-alpine AS caddy

FROM ghcr.io/astral-sh/uv:python3.14-trixie-slim

RUN apt-get update \
 && apt-get install -y --no-install-recommends aria2 ca-certificates curl procps \
 && rm -rf /var/lib/apt/lists/*

COPY --from=caddy /usr/bin/caddy /usr/bin/caddy

RUN --mount=type=bind,source=dist,target=/dist \
    wheel=$(ls /dist/sylphd-*.whl) \
 && uv pip install --system --only-binary :all: --find-links /dist "sylphd[server] @ file://$wheel"

COPY web /srv/web
COPY deploy/container/Caddyfile deploy/container/Caddyfile.web /etc/sylphd/
COPY --chmod=0755 deploy/container/sylphd-setup deploy/container/sylphd-serve deploy/container/sylphd-serve-caddy /usr/local/bin/

# Persist Caddy certificates and ACME account keys under /var/lib/caddy.
ENV XDG_DATA_HOME=/var/lib/caddy \
    XDG_CONFIG_HOME=/var/lib/caddy/config \
    PYTHONUNBUFFERED=1

EXPOSE 80 443 8080
STOPSIGNAL SIGINT

HEALTHCHECK --interval=30s --timeout=5s --start-period=120s --retries=3 \
    CMD test -S /tmp/sylphd.sock && curl -fsS --unix-socket /tmp/sylphd.sock http://localhost/health >/dev/null || curl -fsS http://127.0.0.1:8080/health >/dev/null

CMD ["sylphd-serve-caddy"]
