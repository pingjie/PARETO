#!/usr/bin/env node
import path from 'node:path';
import { pathToFileURL, fileURLToPath } from 'node:url';

const selfDir = path.dirname(fileURLToPath(import.meta.url));
const mcpEntry = path.resolve(selfDir, '../../../mcp/pareto-mcp.mjs');
await import(pathToFileURL(mcpEntry).href);
