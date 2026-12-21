# Self-hosting sylphd

The simplest way to self-host a sylphd server is the official container image
(`abrincagenomics/sylphd`), which bundles `sylphd[server]`, Caddy (automatic HTTPS), `aria2c`,
and the browser web UI (`web/`).

## Requirements

- **Disk:** ~33 GB for GlobDB r232 + UHGV + RefSeq fungi (~20 GB for GTDB r232).
- **RAM:** 8 GiB minimum / 10 GiB comfortable for GlobDB (6 GiB for GTDB).
- **Ports:** TCP 80 and 443 open, with a DNS record pointing at the host.

On a rootless Podman host, allow binding ports 80 and 443 once:

```bash
echo "net.ipv4.ip_unprivileged_port_start=80" | sudo tee /etc/sysctl.d/99-podman-ports.conf
sudo sysctl --system
```

## 1. Download and build the databases

```bash
mkdir -p db caddy
podman run --rm -v ./db:/data abrincagenomics/sylphd:latest sylphd-setup globdb
```

Use `sylphd-setup gtdb` instead for the smaller GTDB r232 setup.

## 2. Run the server

### GlobDB configuration (the public instance)

```bash
podman run -d --name sylphd --restart=unless-stopped \
  --memory=9.5g --memory-swap=9.5g \
  -p 80:80 -p 443:443 \
  -v ./db:/data:ro \
  -v ./caddy:/var/lib/caddy \
  -e SYLPHD_DOMAIN=sylphd.example.org \
  -e SYLPHD_PRESET=globdb \
  abrincagenomics/sylphd:latest
```

- **Web UI:** Enabled by default at `/` on the same domain; set `-e SYLPHD_WEB=0` for API-only.
- **Public policy flags:** By default `sylphd-serve-caddy` uses `sylphd serve`'s built-in defaults.
  For a public server, append your limits:
  ```bash
  ... abrincagenomics/sylphd:latest sylphd-serve-caddy \
    --allow-sequences --max-contigs 100 --max-queue 16 \
    --max-upload-mb 200 --rate-limit 10/min --cors-origin '*'
  ```
- **Custom Caddyfile / TLS certs:** Mount your own file at `/etc/sylphd/Caddyfile.web` (or `/etc/sylphd/Caddyfile` with `SYLPHD_WEB=0`).
- **Behind an existing reverse proxy (no Caddy):** Use `sylphd-serve` instead of `sylphd-serve-caddy`
  and publish `-p 127.0.0.1:8080:8080`.
- **Usage statistics:** Mount `-v ./usage:/usage` and pass `--usage-db /usage/usage.sqlite`.

### GTDB configuration (alternative)

Same command with `-e SYLPHD_PRESET=gtdb` and `--memory=6g --memory-swap=6g`.

## Operations

```bash
podman ps                              # health status
podman logs -f sylphd                  # sylphd + Caddy logs
curl -s https://sylphd.example.org/info | jq .
```

To upgrade, pull the new tag and recreate the container — databases in `./db` and TLS certificates
in `./caddy` are preserved.
