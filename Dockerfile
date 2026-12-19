FROM python:3.12-slim

LABEL org.opencontainers.image.title="panel-coverage-guard" \
      org.opencontainers.image.version="2.4.0" \
      org.opencontainers.image.description="Zero-dependency oncology CNA panel-coverage, purity/LOH/CHIP, and biomarker trial eligibility guard" \
      org.opencontainers.image.source="https://github.com/founden-bot/panel-coverage-guard" \
      org.opencontainers.image.licenses="Apache-2.0"

WORKDIR /app
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
RUN pip install --no-cache-dir . && panel-coverage-guard --self-test

ENTRYPOINT ["panel-coverage-guard"]
CMD ["--help"]
