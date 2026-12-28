# App interface source

The page layout is in `../src/view/index.html`, and `src/hdwgcna.ts` connects it to
the MCP client. Build the page with Node.js:

```sh
npm ci
npm run build
```

The result is written to `../hdwgcna_mcp_app/view/dist/index.html`.
