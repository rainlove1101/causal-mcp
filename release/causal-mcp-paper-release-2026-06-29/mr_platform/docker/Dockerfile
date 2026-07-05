# MR Analysis MCP Server - Docker Setup

FROM python:3.12-slim

# System dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    curl \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

# Install plink2 for LD clumping (optional, enables full LD functionality)
# RUN curl -L https://s3.amazonaws.com/plink2-assets/plink2_linux_amd64.zip -o /tmp/plink2.zip \
#     && unzip /tmp/plink2.zip -d /usr/local/bin/ \
#     && rm /tmp/plink2.zip

# Set up app directory
WORKDIR /app

# Install Python dependencies
COPY pyproject.toml .
RUN pip install --no-cache-dir --break-system-packages .

# Copy application code
COPY src/ ./src/
COPY tests/ ./tests/

# Install in development mode
RUN pip install --no-cache-dir -e . --break-system-packages

# Create data directories
RUN mkdir -p /data/gwas_cache /data/sessions /data/ld_reference

# Environment
ENV PYTHONUNBUFFERED=1
ENV GWAS_CACHE_DIR=/data/gwas_cache
ENV SESSION_DIR=/data/sessions
ENV LD_REFERENCE_DIR=/data/ld_reference

# Default command: start MCP server
ENTRYPOINT ["python", "-m", "mr_analysis_mcp.server"]
