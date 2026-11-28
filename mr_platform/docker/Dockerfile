# MR Analysis MCP Server - Docker Setup

FROM python:3.12-slim

# Install plink2 for LD clumping (optional, enables full LD functionality)
# RUN curl -L https://s3.amazonaws.com/plink2-assets/plink2_linux_amd64.zip -o /tmp/plink2.zip \
#     && unzip /tmp/plink2.zip -d /usr/local/bin/ \
#     && rm /tmp/plink2.zip

# Set up app directory
WORKDIR /app

# Copy application code and the compact bundled GWAS database. Large optional
# QTL collections are mounted separately when an installation needs them.
COPY pyproject.toml README.md ./
COPY src/ ./src/
COPY tests/ ./tests/
RUN mkdir -p ./data/gwas_db

# Install in development mode
RUN pip install --no-cache-dir --index-url https://pypi.tuna.tsinghua.edu.cn/simple \
    -e . --break-system-packages

# Create data directories
RUN mkdir -p /data/gwas_cache /data/sessions /data/ld_reference

# Environment
ENV PYTHONUNBUFFERED=1
ENV GWAS_CACHE_DIR=/data/gwas_cache
ENV SESSION_DIR=/data/sessions
ENV LD_REFERENCE_DIR=/data/ld_reference

# The public web container proxies requests to this internal HTTP bridge.
EXPOSE 8765
ENTRYPOINT ["python", "-m", "mr_analysis_mcp.http_bridge", "--host", "0.0.0.0", "--port", "8765"]
