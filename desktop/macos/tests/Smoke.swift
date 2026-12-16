import AppKit
import WebKit

// Included only in the integration-test build.
final class Smoke {
    private let env = ProcessInfo.processInfo.environment
    private var timer: Timer?
    private var step = 0
    private var stepStart = ProcessInfo.processInfo.systemUptime
    private var polling = false
    private var exportPending = false

    private struct Check {
        let tab: String
        let selector: String
        var download: String? = nil
    }
    private let checks = [
        Check(tab: "Volcano", selector: "#volcano-volcano_plot img", download: "volcano-download_plot"),
        Check(tab: "QC", selector: "#qc-pca_plot img"),
        Check(tab: "Heatmap", selector: "#heatmap-heatmap_plot img"),
        Check(tab: "Boxplots", selector: "#boxplots-boxplot img"),
        Check(tab: "Enrichment", selector: "#enrichment-cp_plots_ui img"),
        Check(tab: "Settings", selector: "#settings-group_by option:checked"),
        Check(tab: "DE Table", selector: "#de_table-filtered_tbl tbody tr", download: "de_table-download_filtered")
    ]

    func start(_ app: Explorer) {
        guard let project = env["EXPLORER_TEST_PROJECT"], env["EXPLORER_TEST_OUTPUT"] != nil else {
            failed("Missing GUI test project or output.")
            return
        }
        DispatchQueue.main.asyncAfter(deadline: .now() + 180) { self.failed("Timed out at step \(self.step).") }
        app.openProject(URL(fileURLWithPath: project))
    }

    func loaded(_ view: WKWebView, _ app: Explorer) {
        timer?.invalidate()
        guard step < checks.count else { failed("Unexpected page load"); return }
        selectTab(view)
        timer = Timer.scheduledTimer(withTimeInterval: 0.4, repeats: true) { [weak self, weak view, weak app] _ in
            guard let self, let view, let app else { return }
            self.poll(view, app)
        }
    }

    private func selectTab(_ view: WKWebView) {
        stepStart = ProcessInfo.processInfo.systemUptime
        let tab = checks[step].tab
        view.evaluateJavaScript("document.querySelector('a[data-value=\"\(tab)\"]').click()")
    }

    private func poll(_ view: WKWebView, _ app: Explorer) {
        guard !polling, !exportPending else { return }
        let check = checks[step]
        if ProcessInfo.processInfo.systemUptime - stepStart > 35 {
            view.evaluateJavaScript("Array.from(document.querySelectorAll('.shiny-output-error')).map(x => x.textContent).join(' | ')") { result, _ in
                self.failed("Timed out on \(check.tab). \(result ?? "")")
            }
            timer?.invalidate()
            return
        }
        polling = true
        view.evaluateJavaScript("""
          (() => {
            const heading = document.querySelector('#contrast_heading h2');
            if (!heading || heading.textContent.startsWith('Select ')) return '';
            const node = document.querySelector('\(check.selector)');
            if (!node || (node.tagName === 'IMG' && (!node.complete || node.naturalWidth < 100))) return '';
            return heading.textContent + ' | ' + (node.tagName === 'IMG' ? node.naturalWidth + '×' + node.naturalHeight : node.textContent.trim());
          })()
          """) { result, _ in
            self.polling = false
            guard let value = result as? String, !value.isEmpty else { return }
            print("PASS \(check.tab): \(value.prefix(120))")
            fflush(stdout)
            if let id = check.download {
                self.exportPending = true
                view.evaluateJavaScript("document.getElementById('\(id)').click()")
            } else {
                self.next(view, app)
            }
        }
    }

    private func next(_ view: WKWebView, _ app: Explorer) {
        step += 1
        exportPending = false
        if step < checks.count {
            selectTab(view)
        } else {
            timer?.invalidate()
            let invalid = URL(fileURLWithPath: env["EXPLORER_TEST_OUTPUT"]!).appendingPathComponent("Incomplete Project")
            app.openProject(invalid)
        }
    }

    func automatedDestination(_ filename: String) -> URL? {
        guard env["EXPLORER_TEST_NATIVE_PANEL"] != "1", let output = env["EXPLORER_TEST_OUTPUT"] else { return nil }
        return URL(fileURLWithPath: output, isDirectory: true).appendingPathComponent(filename)
    }

    func prepare(_ panel: NSSavePanel) {
        panel.directoryURL = URL(fileURLWithPath: env["EXPLORER_TEST_OUTPUT"]!, isDirectory: true)
    }

    func saved(_ url: URL, _ app: Explorer) {
        print("PASS exported \(url.lastPathComponent)")
        guard let view = app.testWebView else { failed("Web view disappeared during export"); return }
        next(view, app)
    }

    func handlesFailure(_ message: String, _ app: Explorer) -> Bool {
        guard step == checks.count, message.contains("DE_calling") else {
            failed(message)
            return true
        }
        print("PASS incomplete project: \(message.trimmingCharacters(in: .newlines))")
        if let nextProject = env["EXPLORER_TEST_SECOND_PROJECT"] {
            step = 0
            let reopened = URL(fileURLWithPath: env["EXPLORER_TEST_OUTPUT"]!).appendingPathComponent("reopened")
            if !FileManager.default.fileExists(atPath: reopened.path) {
                try? FileManager.default.createDirectory(at: reopened, withIntermediateDirectories: false)
                app.openProject(URL(fileURLWithPath: nextProject))
                return true
            }
        }
        print("PASS GUI checks")
        NSApp.terminate(nil)
        return true
    }

    private func failed(_ message: String) {
        FileHandle.standardError.write(Data(("GUI test failed: " + message + "\n").utf8))
        NSApp.terminate(nil)
    }
}
