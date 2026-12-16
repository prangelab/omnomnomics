import Foundation
import Darwin

struct ExplorerError: LocalizedError {
    let message: String
    init(_ message: String) { self.message = message }
    var errorDescription: String? { message }
}

final class Backend {
    let process = Process()
    let project: URL
    let token = UUID().uuidString
    let directory: URL
    private var readiness: Timer?
    private var log: FileHandle?
    private var stopping = false
    private let files = FileManager.default

    init(project: URL) throws {
        self.project = project.standardizedFileURL
        directory = files.temporaryDirectory.appendingPathComponent("omnomnomics-" + UUID().uuidString)
        try files.createDirectory(at: directory, withIntermediateDirectories: false,
                                  attributes: [.posixPermissions: 0o700])
    }

    func launch(ready: @escaping (URL) -> Void, failed: @escaping (String) -> Void) throws {
        guard let resources = Bundle.main.resourceURL, let hostExecutable = Bundle.main.executableURL else {
            throw ExplorerError("Missing app resources.")
        }
        let executable = hostExecutable.deletingLastPathComponent().appendingPathComponent("ExplorerR")
        let rHome = resources.appendingPathComponent("R", isDirectory: true)
        let launcher = resources.appendingPathComponent("launch.R").path
        let appDir = resources.appendingPathComponent("shiny_app").path
        let backendArgs = [appDir, String(getpid())]
        var runtimeEnvironment: [String: String] = [:]
        if files.isExecutableFile(atPath: executable.path) {
            process.executableURL = executable
            process.arguments = ["--vanilla", "--slave", "--file=" + launcher, "--args"] + backendArgs
            runtimeEnvironment["R_HOME"] = rHome.path
        } else {
            let marker = resources.appendingPathComponent("development-rscript")
            guard let runtime = try? String(contentsOf: marker, encoding: .utf8).trimmingCharacters(in: .newlines),
                  files.isExecutableFile(atPath: runtime) else {
                throw ExplorerError("The Explorer R runtime is missing. Reinstall the app.")
            }
            process.executableURL = URL(fileURLWithPath: runtime)
            process.arguments = ["--vanilla", launcher] + backendArgs
        }
        let logURL = directory.appendingPathComponent("backend.log")
        guard files.createFile(atPath: logURL.path, contents: nil) else {
            throw ExplorerError("Could not create the backend log.")
        }
        log = try FileHandle(forWritingTo: logURL)
        process.standardOutput = log
        process.standardError = log
        process.standardInput = FileHandle.nullDevice
        process.currentDirectoryURL = directory
        process.environment = [
            "PATH": "/usr/bin:/bin", "HOME": directory.path, "TMPDIR": directory.path,
            "XDG_CACHE_HOME": directory.path, "R_LIBS_USER": directory.appendingPathComponent("library").path,
            "LANG": "en_US.UTF-8", "OMNOMNOMICS_DE_APP_PROJECT": project.path,
            "OMNOMNOMICS_SESSION": token
        ].merging(runtimeEnvironment) { _, value in value }
        process.terminationHandler = { [weak self] _ in
            DispatchQueue.main.async {
                guard let self, !self.stopping else { return }
                let message = (try? String(contentsOf: logURL, encoding: .utf8)) ?? ""
                failed(message.isEmpty ? "The R backend exited unexpectedly." : String(message.suffix(1800)))
            }
        }
        try process.run()
        let deadline = ProcessInfo.processInfo.systemUptime + 60
        readiness = Timer.scheduledTimer(withTimeInterval: 0.1, repeats: true) { [weak self] timer in
            guard let self else { timer.invalidate(); return }
            if let value = try? String(contentsOf: self.directory.appendingPathComponent("ready"), encoding: .utf8),
               let url = URL(string: value.trimmingCharacters(in: .newlines)),
               url.scheme == "http", url.host == "127.0.0.1", url.port != nil, self.process.isRunning {
                timer.invalidate()
                ready(url)
            } else if ProcessInfo.processInfo.systemUptime >= deadline {
                timer.invalidate()
                failed("The R backend did not become ready within 60 seconds.")
            }
        }
    }

    func stop() {
        guard !stopping else { return }
        stopping = true
        readiness?.invalidate()
        process.terminationHandler = nil
        if process.isRunning {
            process.terminate()
            let deadline = ProcessInfo.processInfo.systemUptime + 0.8
            while process.isRunning && ProcessInfo.processInfo.systemUptime < deadline {
                Thread.sleep(forTimeInterval: 0.02)
            }
            if process.isRunning { kill(process.processIdentifier, SIGKILL) }
            process.waitUntilExit()
        }
        try? log?.close()
        try? files.removeItem(at: directory)
    }
}
