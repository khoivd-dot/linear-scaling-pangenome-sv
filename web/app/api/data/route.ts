import { NextResponse } from "next/server"
import fs from "fs"
import path from "path"

// Read once, at build time: the static export for GitHub Pages needs this.
export const dynamic = "force-static"

export async function GET() {
  try {
    const p = path.join(process.cwd(), "public", "data", "latest.json")
    return NextResponse.json(JSON.parse(fs.readFileSync(p, "utf-8")))
  } catch {
    return NextResponse.json({
      data_mode: "synthetic",
      run: { run_id: "placeholder", pipeline_version: "0.1.0", mode: "placeholder" },
      metrics: {}, samples: [],
      message: "No data yet. Run: make demo",
    })
  }
}
