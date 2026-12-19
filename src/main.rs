#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use std::path::PathBuf;

fn main() -> eframe::Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    // Release builds on Windows have no console of their own: with arguments
    // (command-line use), write to the console Phloem was started from.
    #[cfg(all(windows, not(debug_assertions)))]
    if !args.is_empty() {
        extern "system" {
            fn AttachConsole(process_id: u32) -> i32;
        }
        const ATTACH_PARENT_PROCESS: u32 = u32::MAX;
        unsafe {
            AttachConsole(ATTACH_PARENT_PROCESS);
        }
    }
    if let Some(cmd) = args.first().filter(|a| phloem::cli::COMMANDS.contains(&a.as_str())) {
        if let Err(e) = phloem::cli::run(cmd, &args[1..]) {
            eprintln!("error: {:#}", e);
            std::process::exit(1);
        }
        return Ok(());
    }
    let files: Vec<PathBuf> = args.iter().map(PathBuf::from).collect();
    let icon = eframe::icon_data::from_png_bytes(include_bytes!("../assets/logo/window-icon.png")).expect("the window icon is a valid PNG");
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default().with_title("Phloem").with_icon(icon).with_inner_size([1200.0, 800.0]).with_drag_and_drop(true),
        ..Default::default()
    };
    eframe::run_native("Phloem", options, Box::new(move |cc| Ok(Box::new(phloem::app::PhloemApp::new(cc, files)))))
}
